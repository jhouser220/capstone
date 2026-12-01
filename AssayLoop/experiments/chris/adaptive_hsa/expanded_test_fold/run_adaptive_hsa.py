
import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from scipy.stats import rankdata

from assaybench.core.types import ModelPrediction
from assaybench.data.screens import gene_universe

from assayloop.tasks.screen_sets import load_screens

from assayloop.experiment.runner import (
    RunConfig,
    run_one_screen
)

from assayloop.acquisitions.greedy_from_model import (
    GreedyFromModel
)

from assayloop.acquisitions.glm_handoff_acq import (
    GlmHandoffAcquisition
)

from experiments.odysseus.assayloop_comparison.adapter import (
    Recipient,
    SourceState
)

from experiments.odysseus.assayloop_comparison.assets import (
    HistoricalBank
)


# ============================================================
# 1. FIXED EXPERIMENTAL PARAMETERS
# ============================================================

INITIAL_HSA_WEIGHT = 0.75

MIN_HSA_WEIGHT = 0.10
MAX_HSA_WEIGHT = 0.90

LEARNING_RATE = 2.0

# Downweight feedback from batches with few hits or non-hits.
SUPPORT_SHRINKAGE = 10.0


def logit(p):
    return math.log(p / (1.0 - p))


def sigmoid(x):
    return 1.0 / (1.0 + math.exp(-x))


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def percentile_ranks(scores):
    """
    Normalize score scales through ranking.

    AssayFormer and HSA have different score distributions.
    Blending raw scores directly could be misleading.
    """

    values = np.asarray(scores, dtype=float)

    if not np.isfinite(values).all():
        raise ValueError("Non-finite prediction scores")

    if len(values) <= 1:
        return np.ones(len(values), dtype=float)

    ranks = rankdata(values, method="average")

    return (ranks - 1.0) / (len(values) - 1.0)


def binary_auc(labels, scores):
    """
    Calculate ranking quality on newly measured outcomes only.

    Returns None when a batch does not contain both hits
    and non-hits.
    """

    labels = np.asarray(labels, dtype=int)
    scores = np.asarray(scores, dtype=float)

    positives = labels == 1
    negatives = labels == 0

    n_pos = int(positives.sum())
    n_neg = int(negatives.sum())

    if n_pos == 0 or n_neg == 0:
        return None

    ranks = rankdata(scores, method="average")

    return float(
        (
            ranks[positives].sum()
            - n_pos * (n_pos + 1) / 2.0
        )
        / (n_pos * n_neg)
    )


# ============================================================
# 3. ADAPTIVE MODEL
# ============================================================

class AdaptiveHSAModel:

    def __init__(
        self,
        source,
        historical,
        adaptive=True
    ):

        self.source = source
        self.historical = historical
        self.adaptive = adaptive

        self.reset()


    def name(self):

        if self.adaptive:
            return "adaptive_hsa"

        return "fixed_hsa_blend"


    def coverage(self, candidates):

        return self.source.coverage(candidates)


    def reset(self):

        self.historical.reset()

        self.log_odds = logit(INITIAL_HSA_WEIGHT)

        self.previous_predictions = {}

        self.n_seen = 0

        self.audit = []


    @property
    def hsa_weight(self):

        return sigmoid(self.log_odds)


    def update_weight(self, observations):

        """
        Evaluate predictions saved BEFORE the previous
        batch's outcomes were revealed.

        This is a prequential update:
        predict -> observe -> evaluate -> adapt.
        """

        new_observations = observations[self.n_seen:]

        self.n_seen = len(observations)

        evidence = {
            "feedback_measured": 0,
            "feedback_hits": 0,
            "feedback_nonhits": 0,
            "auc_assayformer": None,
            "auc_hsa": None,
            "weight_updated": False
        }

        if not new_observations:
            return evidence

        labels = []
        af_scores = []
        hsa_scores = []

        for obs in new_observations:

            # Do not treat missing measurements as
            # biological non-hits.
            if not obs.metadata.get("in_library", False):
                continue

            gene = obs.candidate

            if gene not in self.previous_predictions:
                raise RuntimeError(
                    f"Missing prior prediction for {gene}"
                )

            af_score, hsa_score = (
                self.previous_predictions[gene]
            )

            labels.append(
                int(bool(obs.label["hit"]))
            )

            af_scores.append(af_score)
            hsa_scores.append(hsa_score)

        n_pos = sum(labels)
        n_neg = len(labels) - n_pos

        evidence.update({
            "feedback_measured": len(labels),
            "feedback_hits": n_pos,
            "feedback_nonhits": n_neg
        })

        af_auc = binary_auc(labels, af_scores)
        hsa_auc = binary_auc(labels, hsa_scores)

        evidence["auc_assayformer"] = af_auc
        evidence["auc_hsa"] = hsa_auc

        if af_auc is None or hsa_auc is None:
            return evidence

        # Reduce the influence of small or highly imbalanced
        # batches.
        support = min(n_pos, n_neg)

        reliability = (
            support /
            (support + SUPPORT_SHRINKAGE)
        )

        advantage = hsa_auc - af_auc

        evidence["auc_advantage_hsa"] = advantage
        evidence["reliability"] = reliability

        if self.adaptive:

            self.log_odds += (
                LEARNING_RATE
                * reliability
                * advantage
            )

            self.log_odds = float(np.clip(
                self.log_odds,
                logit(MIN_HSA_WEIGHT),
                logit(MAX_HSA_WEIGHT)
            ))

            evidence["weight_updated"] = True

        return evidence


    def predict(
        self,
        observations,
        candidates,
        task_context=None
    ):

        if not candidates:
            return ModelPrediction(scores={})

        # Only outcomes revealed before this decision
        # can influence the weight.
        evidence = self.update_weight(observations)

        af_prediction = self.source.predict(
            observations,
            candidates,
            task_context
        )

        hsa_prediction = self.historical.predict(
            observations,
            candidates,
            task_context
        )

        af_scores = [
            af_prediction.scores[g]
            for g in candidates
        ]

        hsa_scores = [
            hsa_prediction.scores[g]
            for g in candidates
        ]

        af_ranks = percentile_ranks(af_scores)
        hsa_ranks = percentile_ranks(hsa_scores)

        w = self.hsa_weight

        # Larger scores mean higher acquisition priority.
        combined = (
            (1.0 - w) * af_ranks
            + w * hsa_ranks
        )

        # Preserve current predictions so that the next
        # decision can evaluate them without leakage.
        self.previous_predictions = {
            g: (
                float(af_ranks[i]),
                float(hsa_ranks[i])
            )
            for i, g in enumerate(candidates)
        }

        self.audit.append({
            "round": len(self.audit) + 1,
            "hsa_weight": float(w),
            "assayformer_weight": float(1.0 - w),
            "observations_seen": len(observations),
            **evidence
        })

        return ModelPrediction(
            scores={
                g: float(combined[i])
                for i, g in enumerate(candidates)
            }
        )


# ============================================================
# 4. LOAD ORIGINAL MATCHED-HANDOFF IMPLEMENTATION
# ============================================================

def load_original_runner(path):

    spec = importlib.util.spec_from_file_location(
        "original_chris_runner",
        path
    )

    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    return module


# ============================================================
# 5. RUN A SINGLE EXTENSION ARM
# ============================================================

def run_extension(
    rec,
    universe,
    warm_rounds,
    checkpoint,
    bank_dir,
    device,
    arm,
    original
):

    sid = rec.dataset_name

    desc = original.cached_description(rec)

    source = original.source_model(
        checkpoint,
        sid,
        desc,
        device
    )

    bank = HistoricalBank.load(
        bank_dir / f"{sid}.npz"
    )

    historical = Recipient(
        "historical_only",
        source,
        SourceState(source, desc),
        bank,
        sid,
        draw=0
    )

    model = AdaptiveHSAModel(
        source=source,
        historical=historical,
        adaptive=(arm == "AdaptiveHSA")
    )

    acquisition = GlmHandoffAcquisition(
        rounds=warm_rounds,
        n_warm=3,
        base=GreedyFromModel(seed=0, epsilon=0),
        retain=None,
        rank="model"
    )

    config = RunConfig(
        model="amortized_ranker",
        acq="greedy",
        batch_size=100,
        n_steps=10,
        warm_start_size=0,
        seed=0,
        model_overrides={},
        acq_overrides={},
        metrics=["hits_auc", "batch_hits"],
        universe_genes=list(universe),
        max_shortfall_frac=None,
        persist=False
    )

    result = run_one_screen(
        rec,
        config,
        run_id=f"adaptive-hsa-{sid}-{arm}",
        sweep_id="adaptive_hsa",
        verbose=False,
        model_obj=model,
        acq_obj=acquisition
    )

    history = result.history

    assert len(history) == 10, (
        f"{sid}/{arm}: incomplete campaign"
    )

    # Verify identical GPT-OSS warm-start selections.
    for i in range(3):

        actual = list(history[i].acquired_batch or [])

        assert actual == list(warm_rounds[i]), (
            f"{sid}/{arm}: warm-start mismatch at round {i+1}"
        )

    # Ensure a matched numerical selection budget.
    assert all(
        len(step.acquired_batch or []) == 100
        for step in history[3:]
    ), f"{sid}/{arm}: numerical batch shortfall"

    picks = [
        gene
        for step in history
        for gene in (step.acquired_batch or [])
    ]

    assert len(picks) == len(set(picks)), (
        f"{sid}/{arm}: repeated selections"
    )

    library = set(rec.genes)

    measured = sum(
        gene in library
        for gene in picks
    )

    final = history[-1].metrics

    hits = int(final["n_hits"])

    row = {
        "screen": sid,
        "arm": arm,
        "protocol": "handoff",
        "n_genes": int(rec.num_genes),
        "total_hits": int(rec.total_hits),
        "hit_density": float(
            rec.total_hits / rec.num_genes
        ),
        "picks": len(picks),
        "n_measured": int(measured),
        "n_unknown": len(picks) - measured,
        "hits": hits,
        "recall": float(hits / rec.total_hits),
        "ef": float(
            final["n_hits_vs_random"]
        ),
        "round_cumulative_hits": json.dumps([
            int(s.metrics["n_hits"])
            for s in history
        ]),
        "picks_sha": hashlib.sha256(
            "\n".join(picks).encode()
        ).hexdigest()[:16],
        "final_hsa_weight": float(model.hsa_weight)
    }

    audit = [
        {
            "screen": sid,
            "arm": arm,
            **entry
        }
        for entry in model.audit
    ]

    return row, audit


# ============================================================
# 6. MAIN EXPERIMENT LOOP
# ============================================================

def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("--runner", required=True, type=Path)
    parser.add_argument("--warm", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--banks", required=True, type=Path)
    parser.add_argument("--checkpoint", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--limit", type=int, default=0)

    args = parser.parse_args()

    original = load_original_runner(args.runner)

    warm = json.loads(args.warm.read_text())

    reference = pd.read_csv(
        args.reference,
        dtype={"screen": str}
    )

    # Same candidate universe as the original
    # 15-screen GPT-OSS experiment.
    all_screens = load_screens(
        target_set="paper_test"
    )

    universe = sorted(
        gene_universe(
            all_screens,
            min_screen_freq=2
        )
    )

    screen_by = {
        s.dataset_name: s
        for s in all_screens
    }

    ids = sorted(warm)

    assert len(ids) == 15

    if args.limit > 0:
        ids = ids[:args.limit]

    device = (
        "cuda" if torch.cuda.is_available()
        else "cpu"
    )

    print("Device:", device, flush=True)
    print("Candidate universe:", len(universe))
    print("Selected screens:", len(ids))
    print("Screen IDs:", ids)

    # Version results according to the code and warm starts.
    # This prevents accidentally mixing different variants.
    fingerprint = hashlib.sha256(
        Path(__file__).read_bytes()
        + args.runner.read_bytes()
        + args.warm.read_bytes()
    ).hexdigest()[:12]

    output = args.out / fingerprint
    output.mkdir(parents=True, exist_ok=True)

    partial = output / "completed_arms"
    partial.mkdir(exist_ok=True)

    arms = [
        "AssayFormer",
        "HSA",
        "FixedBlend",
        "AdaptiveHSA"
    ]

    rows = []
    all_audit = []

    for i, sid in enumerate(ids, 1):

        rec = screen_by[sid]

        rounds = warm[sid]

        assert len(rounds) == 3

        print(
            f"\n===== SCREEN {i}/{len(ids)}: {sid} =====",
            flush=True
        )

        for arm in arms:

            save_file = partial / f"{sid}_{arm}.json"

            if save_file.exists():

                cached = json.loads(
                    save_file.read_text()
                )

                row = cached["row"]
                audit = cached.get("audit", [])

                print(
                    "Reusing completed arm:",
                    sid, arm,
                    flush=True
                )

            else:

                print("Running:", arm, flush=True)

                if arm in ("AssayFormer", "HSA"):

                    row = original.run_arm(
                        rec=rec,
                        universe=universe,
                        rounds=rounds,
                        checkpoint=args.checkpoint,
                        bank_dir=args.banks,
                        arm=arm,
                        device=device,
                        protocol="handoff",
                        atlas=None
                    )

                    audit = []

                    row["final_hsa_weight"] = (
                        1.0 if arm == "HSA" else 0.0
                    )

                    # Compare reproduced baseline against
                    # the original committed results.
                    ref = reference[
                        (reference["screen"] == sid)
                        & (reference["arm"] == arm)
                    ]

                    assert len(ref) == 1

                    ref = ref.iloc[0]

                    row["reference_hits_match"] = bool(
                        int(ref["hits"]) == row["hits"]
                    )

                    row["reference_picks_match"] = bool(
                        int(ref["picks"]) == row["picks"]
                    )

                    row["reference_hash_match"] = bool(
                        str(ref["picks_sha"]) == row["picks_sha"]
                    )

                    if not row["reference_hits_match"]:

                        print(
                            "WARNING: baseline hits differ "
                            "from committed reference:",
                            int(ref["hits"]),
                            "vs",
                            row["hits"]
                        )

                else:

                    row, audit = run_extension(
                        rec=rec,
                        universe=universe,
                        warm_rounds=rounds,
                        checkpoint=args.checkpoint,
                        bank_dir=args.banks,
                        device=device,
                        arm=arm,
                        original=original
                    )

                expected_picks = (
                    sum(len(r) for r in rounds) + 700
                )

                assert row["picks"] == expected_picks, (
                    f"{sid}/{arm}: unequal selection budget"
                )

                # Save after every completed arm.
                tmp = save_file.with_suffix(".tmp")

                tmp.write_text(json.dumps(
                    {
                        "row": row,
                        "audit": audit
                    },
                    indent=2
                ))

                tmp.replace(save_file)

            rows.append(row)
            all_audit.extend(audit)

            pd.DataFrame(rows).to_csv(
                output / "adaptive_hsa_results.csv",
                index=False
            )

            pd.DataFrame(all_audit).to_csv(
                output / "adaptive_hsa_weight_history.csv",
                index=False
            )

            print(
                f"{arm:15s} "
                f"hits={row['hits']:4d} | "
                f"recall={row['recall']:.4f} | "
                f"EF={row['ef']:.3f} | "
                f"measured={row['n_measured']} | "
                f"HSA weight={row['final_hsa_weight']:.3f}",
                flush=True
            )

            if torch.cuda.is_available():
                torch.cuda.empty_cache()

    # ========================================================
    # 7. FINAL ANALYSIS
    # ========================================================

    df = pd.DataFrame(rows)

    assert len(df) == len(ids) * len(arms)

    df["measured_hit_rate"] = (
        df["hits"] / df["n_measured"]
    )

    df["measured_coverage"] = (
        df["n_measured"] / df["picks"]
    )

    summary = df.groupby("arm").agg(
        screens=("screen", "nunique"),
        total_hits=("hits", "sum"),
        mean_recall=("recall", "mean"),
        mean_ef=("ef", "mean"),
        measured=("n_measured", "sum"),
        picks=("picks", "sum")
    )

    summary["pooled_hit_rate"] = (
        summary["total_hits"] / summary["measured"]
    )

    summary["coverage"] = (
        summary["measured"] / summary["picks"]
    )

    summary["recall_delta_vs_HSA_pp"] = (
        (
            summary["mean_recall"]
            - summary.loc["HSA", "mean_recall"]
        ) * 100
    )

    summary["hits_delta_vs_HSA"] = (
        summary["total_hits"]
        - summary.loc["HSA", "total_hits"]
    )

    print("\n===== METHOD SUMMARY =====")
    print(summary.round(4).to_string())

    paired = df.pivot(
        index="screen",
        columns="arm",
        values="recall"
    )

    comparison = pd.DataFrame({

        "HSA_recall": paired["HSA"],

        "AdaptiveHSA_recall": paired["AdaptiveHSA"],

        "FixedBlend_recall": paired["FixedBlend"],

        "Adaptive_vs_HSA_pp": (
            paired["AdaptiveHSA"] - paired["HSA"]
        ) * 100,

        "Adaptive_vs_FixedBlend_pp": (
            paired["AdaptiveHSA"] - paired["FixedBlend"]
        ) * 100

    })

    wins_hsa = int(
        (comparison["Adaptive_vs_HSA_pp"] > 0).sum()
    )

    wins_fixed = int(
        (comparison["Adaptive_vs_FixedBlend_pp"] > 0).sum()
    )

    print("\n===== SCREEN-LEVEL RESULTS =====")
    print(comparison.round(4).to_string())

    print(
        "\nAdaptive HSA recall wins vs HSA:",
        wins_hsa,
        "/",
        len(ids)
    )

    print(
        "Adaptive HSA recall wins vs fixed blend:",
        wins_fixed,
        "/",
        len(ids)
    )

    df.to_csv(
        output / "adaptive_hsa_results.csv",
        index=False
    )

    summary.to_csv(
        output / "adaptive_hsa_summary.csv"
    )

    comparison.to_csv(
        output / "adaptive_hsa_paired_comparison.csv"
    )

    provenance = {
        "method": "Adaptive rank-weighted HSA",
        "initial_hsa_weight": INITIAL_HSA_WEIGHT,
        "minimum_weight": MIN_HSA_WEIGHT,
        "maximum_weight": MAX_HSA_WEIGHT,
        "learning_rate": LEARNING_RATE,
        "support_shrinkage": SUPPORT_SHRINKAGE,
        "feedback": "Previous measured batch AUC",
        "warm_start_rounds": 3,
        "numerical_rounds": 7,
        "batch_size": 100,
        "seed": 0,
        "screen_ids": ids,
        "candidate_universe_size": len(universe),
        "warm_start_sha256": hashlib.sha256(
            args.warm.read_bytes()
        ).hexdigest(),
        "status": "exploratory development evaluation"
    }

    (output / "provenance.json").write_text(
        json.dumps(provenance, indent=2)
    )

    print("\nExperiment results saved to:", output)


if __name__ == "__main__":
    main()
