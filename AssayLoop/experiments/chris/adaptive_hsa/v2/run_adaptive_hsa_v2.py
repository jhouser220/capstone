
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assaybench.data.screens import gene_universe
from assayloop.tasks.screen_sets import load_screens


# ============================================================
# LOAD PRESERVED ADAPTIVE HSA V1
# ============================================================

parser = argparse.ArgumentParser()

parser.add_argument("--v1", required=True, type=Path)
parser.add_argument("--runner", required=True, type=Path)
parser.add_argument("--warm", required=True, type=Path)
parser.add_argument("--banks", required=True, type=Path)
parser.add_argument("--checkpoint", required=True, type=Path)
parser.add_argument("--v1-results", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)

args = parser.parse_args()

fingerprint = hashlib.sha256(
    args.v1.read_bytes()
    + args.runner.read_bytes()
    + args.warm.read_bytes()
).hexdigest()[:12]

assert fingerprint == "aef47288107b", (
    "Original v1 code or inputs have changed."
)

spec = importlib.util.spec_from_file_location(
    "adaptive_hsa_v1",
    args.v1
)

v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)

OriginalAdaptiveModel = v1.AdaptiveHSAModel


# ============================================================
# V2: REGULARIZED CUMULATIVE FEEDBACK
# ============================================================

INITIAL_WEIGHT = 0.75
PRIOR_STRENGTH = 1.0
FEEDBACK_STRENGTH = 2.0


class ConservativeAdaptiveHSA(OriginalAdaptiveModel):

    def name(self):

        return "adaptive_hsa_v2"

    def reset(self):

        super().reset()

        self.cumulative_advantage = 0.0
        self.cumulative_support = 0.0

    def update_weight(self, observations):

        # Reuse v1's leakage-safe scoring mechanism,
        # but disable its original weight update.

        was_adaptive = self.adaptive

        self.adaptive = False

        try:

            evidence = super().update_weight(
                observations
            )

        finally:

            self.adaptive = was_adaptive

        af_auc = evidence.get("auc_assayformer")
        hsa_auc = evidence.get("auc_hsa")

        if af_auc is not None and hsa_auc is not None:

            reliability = evidence["reliability"]

            advantage = hsa_auc - af_auc

            self.cumulative_advantage += (
                reliability * advantage
            )

            self.cumulative_support += reliability

            # Regularized average of all completed
            # batches with valid measured feedback.

            average_advantage = (
                self.cumulative_advantage
                /
                (
                    PRIOR_STRENGTH
                    + self.cumulative_support
                )
            )

            if self.adaptive:

                self.log_odds = (
                    v1.logit(INITIAL_WEIGHT)
                    + FEEDBACK_STRENGTH
                    * average_advantage
                )

                self.log_odds = float(np.clip(
                    self.log_odds,
                    v1.logit(v1.MIN_HSA_WEIGHT),
                    v1.logit(v1.MAX_HSA_WEIGHT)
                ))

                evidence["weight_updated"] = True

        evidence["cumulative_advantage"] = (
            self.cumulative_advantage
        )

        evidence["cumulative_support"] = (
            self.cumulative_support
        )

        evidence["regularized_advantage"] = (
            self.cumulative_advantage
            /
            (
                PRIOR_STRENGTH
                + self.cumulative_support
            )
        )

        return evidence


# Replace model only inside this process.
# The original v1 file remains unchanged.

v1.AdaptiveHSAModel = ConservativeAdaptiveHSA


# ============================================================
# LOAD MATCHED EXPERIMENTAL INPUTS
# ============================================================

original = v1.load_original_runner(args.runner)

warm = json.loads(args.warm.read_text())

baseline = pd.read_csv(
    args.v1_results,
    dtype={"screen": str}
)

assert len(baseline) == 60
assert len(warm) == 15

assert baseline.groupby("arm")["picks"].sum().eq(
    14650
).all()

screens = load_screens(
    target_set="paper_test"
)

universe = sorted(
    gene_universe(
        screens,
        min_screen_freq=2
    )
)

assert len(universe) == 21147

screen_by = {
    s.dataset_name: s
    for s in screens
}

ids = sorted(warm)

# Match the CPU environment used in v1.
device = "cpu"

version = hashlib.sha256(
    Path(__file__).read_bytes()
    + args.v1.read_bytes()
    + args.runner.read_bytes()
    + args.warm.read_bytes()
    + args.v1_results.read_bytes()
).hexdigest()[:12]

out = args.out / version
out.mkdir(parents=True, exist_ok=True)

completed = out / "completed_arms"
completed.mkdir(exist_ok=True)

rows = []
audits = []

print("Adaptive HSA v2")
print("Screens:", len(ids))
print("Candidate universe:", len(universe))
print("Device:", device)
print("Output:", out)


# ============================================================
# RUN V2 ONLY
# ============================================================

for i, sid in enumerate(ids, 1):

    print(
        f"\n===== SCREEN {i}/15: {sid} =====",
        flush=True
    )

    saved = completed / f"{sid}.json"

    if saved.exists():

        data = json.loads(saved.read_text())

        row = data["row"]
        audit = data["audit"]

        print("Reusing completed screen.")

    else:

        # Reuse v1's original acquisition loop,
        # but with the new conservative model.

        row, audit = v1.run_extension(
            rec=screen_by[sid],
            universe=universe,
            warm_rounds=warm[sid],
            checkpoint=args.checkpoint,
            bank_dir=args.banks,
            device=device,
            arm="AdaptiveHSA",
            original=original
        )

        row["arm"] = "AdaptiveHSA_v2"

        for entry in audit:

            entry["arm"] = "AdaptiveHSA_v2"

        tmp = saved.with_suffix(".tmp")

        tmp.write_text(json.dumps(
            {
                "row": row,
                "audit": audit
            },
            indent=2
        ))

        tmp.replace(saved)

    prior = baseline[
        baseline["screen"] == sid
    ]

    assert len(prior) == 4

    assert prior["picks"].eq(row["picks"]).all()

    current_curve = json.loads(
        row["round_cumulative_hits"]
    )

    for _, previous in prior.iterrows():

        previous_curve = json.loads(
            previous["round_cumulative_hits"]
        )

        assert current_curve[:3] == (
            previous_curve[:3]
        ), "Warm-start mismatch"

    previous_hits = prior.set_index("arm")["hits"]

    print(
        f"HSA: {previous_hits['HSA']}"
        f" | Fixed: {previous_hits['FixedBlend']}"
        f" | V1: {previous_hits['AdaptiveHSA']}"
        f" | V2: {row['hits']}"
        f" | Weight: {row['final_hsa_weight']:.3f}",
        flush=True
    )

    rows.append(row)
    audits.extend(audit)

    pd.DataFrame(rows).to_csv(
        out / "v2_results.csv",
        index=False
    )

    pd.DataFrame(audits).to_csv(
        out / "v2_weight_history.csv",
        index=False
    )


# ============================================================
# COMPARE ALL FIVE METHODS
# ============================================================

v2_results = pd.DataFrame(rows)

assert len(v2_results) == 15

combined = pd.concat(
    [baseline, v2_results],
    ignore_index=True
)

assert len(combined) == 75

combined["measured_hit_rate"] = (
    combined["hits"]
    / combined["n_measured"]
)

combined["measured_coverage"] = (
    combined["n_measured"]
    / combined["picks"]
)

summary = combined.groupby("arm").agg(
    screens=("screen", "nunique"),
    total_hits=("hits", "sum"),
    mean_recall=("recall", "mean"),
    mean_ef=("ef", "mean"),
    measured=("n_measured", "sum"),
    picks=("picks", "sum")
)

summary["pooled_hit_rate"] = (
    summary["total_hits"]
    / summary["measured"]
)

summary["coverage"] = (
    summary["measured"]
    / summary["picks"]
)

summary["hits_delta_vs_HSA"] = (
    summary["total_hits"]
    - summary.loc["HSA", "total_hits"]
)

summary["recall_delta_vs_HSA_pp"] = (
    summary["mean_recall"]
    - summary.loc["HSA", "mean_recall"]
) * 100

hits = combined.pivot(
    index="screen",
    columns="arm",
    values="hits"
)

recall = combined.pivot(
    index="screen",
    columns="arm",
    values="recall"
)

print("\n===== FINAL METHOD SUMMARY =====")
print(summary.round(4).to_string())

print("\n===== SCREEN-LEVEL HITS =====")
print(hits.to_string())

print("\n===== V2 PAIRED COMPARISONS =====")

comparison = hits.copy()

for arm in [
    "AssayFormer",
    "HSA",
    "FixedBlend",
    "AdaptiveHSA"
]:

    delta = hits["AdaptiveHSA_v2"] - hits[arm]

    comparison[f"v2_minus_{arm}"] = delta

    print(
        f"V2 vs {arm}: "
        f"{int((delta > 0).sum())} wins, "
        f"{int((delta == 0).sum())} ties, "
        f"{int((delta < 0).sum())} losses; "
        f"{delta.sum():+d} total hits"
    )


# ============================================================
# DID V2 IMPROVE THE ORIGINAL FIVE LOSSES?
# ============================================================

loss_ids = hits.index[
    hits["AdaptiveHSA"] < hits["HSA"]
]

print("\n===== ORIGINAL FIVE LOSING SCREENS =====")

print(
    comparison.loc[loss_ids, [
        "HSA",
        "FixedBlend",
        "AdaptiveHSA",
        "AdaptiveHSA_v2",
        "v2_minus_HSA",
        "v2_minus_AdaptiveHSA"
    ]].to_string()
)

combined.to_csv(
    out / "combined_results.csv",
    index=False
)

summary.to_csv(
    out / "method_summary.csv"
)

comparison.to_csv(
    out / "paired_hit_comparison.csv"
)

recall.to_csv(
    out / "paired_recall_comparison.csv"
)

provenance = {
    "method": "Conservative Adaptive HSA v2",
    "v1_fingerprint": fingerprint,
    "initial_hsa_weight": INITIAL_WEIGHT,
    "prior_strength": PRIOR_STRENGTH,
    "feedback_strength": FEEDBACK_STRENGTH,
    "feedback": "Regularized cumulative batch AUC advantage",
    "device": device,
    "screens": ids,
    "status": "Exploratory development evaluation",
    "baseline_source": str(args.v1_results),
    "version": version
}

(out / "provenance.json").write_text(
    json.dumps(provenance, indent=2)
)

print("\nAll 15 v2 campaigns complete.")
print("Results saved to:", out)
