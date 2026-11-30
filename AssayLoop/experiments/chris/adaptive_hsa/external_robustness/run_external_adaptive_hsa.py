
import argparse
import hashlib
import importlib.util
import itertools
import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

from assaybench.data.screens import gene_universe
from assayloop.tasks.screen_sets import load_screens

# ============================================================
# 1. CONFIGURATION
# ============================================================

SEEDS = [0, 1, 2, 3, 4]
DRAWS = [0, 1]

POSTERIOR_SEEDS = {
    0: 2026101701,
    1: 2026101702
}

ARMS = [
    "HSA",
    "FixedBlend",
    "AdaptiveHSA"
]

COMPARISONS = [
    ("AdaptiveHSA", "HSA"),
    ("AdaptiveHSA", "FixedBlend"),
    ("FixedBlend", "HSA")
]

DEVICE = "cpu"
BOOTSTRAP_REPS = 50000

parser = argparse.ArgumentParser()

for name in [
    "v1",
    "runner",
    "warm",
    "bundle",
    "checkpoint",
    "external",
    "preflight",
    "previous",
    "out"
]:
    parser.add_argument(
        f"--{name}",
        required=True,
        type=Path
    )

args = parser.parse_args()


def sha256_file(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as f:

        for block in iter(
            lambda: f.read(2**20),
            b""
        ):
            h.update(block)

    return h.hexdigest()


# ============================================================
# 2. VERIFY FROZEN ADAPTIVE HSA V1
# ============================================================

fingerprint = hashlib.sha256(
    args.v1.read_bytes()
    + args.runner.read_bytes()
    + args.warm.read_bytes()
).hexdigest()[:12]

assert fingerprint == "aef47288107b"

spec = importlib.util.spec_from_file_location(
    "adaptive_hsa_v1",
    args.v1
)

v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)

original = v1.load_original_runner(args.runner)

assert v1.INITIAL_HSA_WEIGHT == 0.75
assert v1.MIN_HSA_WEIGHT == 0.10
assert v1.MAX_HSA_WEIGHT == 0.90
assert v1.LEARNING_RATE == 2.0
assert v1.SUPPORT_SHRINKAGE == 10.0

print("Frozen Adaptive HSA v1 verified.", flush=True)


# ============================================================
# 3. VERIFY PREVIOUS 600 CAMPAIGNS
# ============================================================

previous_file = (
    args.previous / "combined_600_campaigns.csv"
)

previous = pd.read_csv(
    previous_file,
    dtype={
        "screen": str,
        "publication": str
    }
)

assert len(previous) == 600

assert previous["screen"].nunique() == 20
assert previous["publication"].nunique() == 10

assert previous.groupby("arm")["hits"].sum().to_dict() == {
    "HSA": 56800,
    "FixedBlend": 57343,
    "AdaptiveHSA": 57352
}

assert not previous.duplicated([
    "screen",
    "seed",
    "posterior_draw",
    "arm"
]).any()

previous_provenance = json.loads(
    (args.previous / "provenance.json").read_text()
)

checkpoint_hash = sha256_file(
    args.checkpoint / "model_last.pt"
)

assert checkpoint_hash == (
    previous_provenance["asset_hashes"]["checkpoint"]
)

print("Previous 600 campaigns verified.")
print("Identical checkpoint verified.")


# ============================================================
# 4. LOAD VERIFIED EXTERNAL SCREENS
# ============================================================

screen_file = (
    args.external / "external10_public_rebuild.pkl"
)

with screen_file.open("rb") as f:
    screens = pickle.load(f)

preflight_file = (
    args.preflight / "external_preflight.csv"
)

preflight = pd.read_csv(
    preflight_file,
    dtype={
        "screen": str,
        "publication": str
    }
)

assert len(screens) == 10
assert len(preflight) == 10

assert preflight["ready"].eq(True).all()
assert preflight["counts_verified"].eq(True).all()
assert preflight["embedding_cached"].eq(True).all()

assert not preflight["donor_overlap"].any()
assert not preflight["benchmark_overlap"].any()

publication_map = (
    preflight.set_index("screen")["publication"]
    .to_dict()
)

screen_by = {
    s.dataset_name: s
    for s in screens
}

ids = sorted(screen_by)

assert len(ids) == 10

assert set(ids) == set(publication_map)

assert len(set(publication_map.values())) == 6

assert set(publication_map.values()).isdisjoint(
    set(previous["publication"])
)

assert set(ids).isdisjoint(
    set(previous["screen"])
)

metadata = preflight.set_index("screen")

# Verify saved embeddings against the actual runtime cache.

embedding_file = (
    args.preflight / "external_description_embeddings.npz"
)

embedding_hashes = {}

with np.load(
    embedding_file,
    allow_pickle=False
) as saved_embeddings:

    assert set(saved_embeddings.files) == set(ids)

    for sid in ids:

        rec = screen_by[sid]

        assert rec.num_genes == metadata.loc[sid, "genes"]

        assert rec.total_hits == metadata.loc[sid, "hits"]

        assert len(set(rec.genes)) == rec.num_genes

        desc = original.cached_description(rec)

        assert desc.shape == (1536,)
        assert np.isfinite(desc).all()
        assert np.linalg.norm(desc) > 0

        assert np.array_equal(
            desc,
            saved_embeddings[sid]
        )

        embedding_hashes[sid] = hashlib.sha256(
            desc.tobytes()
        ).hexdigest()

print("All ten external screens verified.")
print("All ten saved embeddings verified.")
print("Six new publications confirmed.")


# ============================================================
# 5. PRESERVE EXISTING CANDIDATE UNIVERSE
# ============================================================

test_screens = load_screens(
    target_set="paper_test"
)

universe = sorted(
    gene_universe(
        test_screens,
        min_screen_freq=2
    )
)

assert len(universe) == 21147

universe_set = set(universe)

print("Frozen candidate universe:", len(universe))


# ============================================================
# 6. REUSE HISTORICAL SUBSPACE
#
# No historical model is refitted.
# Reuse the identical zero-mean bank convention
# from the 600-campaign experiment.
# ============================================================

template = args.bundle / "banks" / "1566.npz"

with np.load(
    template,
    allow_pickle=False
) as b:

    genes = b["genes"].astype(str)
    residual = b["residual"].copy()
    availability = b["availability"].copy()
    scalar_c = float(b["scalar_c"])
    donors = b["donor_publications"].astype(str)

assert len(donors) == 134
assert len(set(donors)) == 134

assert universe_set.issubset(set(genes))

assert set(publication_map.values()).isdisjoint(
    set(donors)
)

# Compare the reused template against the existing
# validation bank to verify the numerical subspace.

validation_reference = (
    args.previous.parent.parent
    / "adaptive_hsa_validation"
    / "7a220308ee80"
    / "banks"
    / "1561.npz"
)

assert validation_reference.exists()

assert sha256_file(validation_reference) == (
    previous_provenance["asset_hashes"]["banks"]["1561"]
)

with np.load(
    validation_reference,
    allow_pickle=False
) as b:

    assert np.array_equal(genes, b["genes"])
    assert np.array_equal(residual, b["residual"])

    assert np.array_equal(
        availability,
        b["availability"]
    )

    assert scalar_c == float(b["scalar_c"])
    assert np.allclose(b["mean"], 0)

    assert np.array_equal(
        donors,
        b["donor_publications"]
    )

print("Identical historical subspace verified.")


# ============================================================
# 7. VERSIONED OUTPUT AND PROVENANCE
# ============================================================

asset_hashes = {
    "checkpoint": checkpoint_hash,
    "historical_template": sha256_file(template),
    "historical_reference": sha256_file(validation_reference),
    "external_screens": sha256_file(screen_file),
    "external_preflight": sha256_file(preflight_file),
    "external_embeddings": sha256_file(embedding_file),
    "previous_results": sha256_file(previous_file),
    "candidate_universe": hashlib.sha256(
        "\n".join(universe).encode()
    ).hexdigest()
}

version = hashlib.sha256(
    Path(__file__).read_bytes()
    + args.v1.read_bytes()
    + args.runner.read_bytes()
    + json.dumps(
        asset_hashes,
        sort_keys=True
    ).encode()
).hexdigest()[:12]

out = args.out / version

out.mkdir(
    parents=True,
    exist_ok=True
)

banks = out / "banks"
banks.mkdir(exist_ok=True)

completed = out / "completed_arms"
completed.mkdir(exist_ok=True)

for sid in ids:

    bank_path = banks / f"{sid}.npz"

    if not bank_path.exists():

        np.savez_compressed(
            bank_path,
            genes=genes,
            residual=residual,
            availability=availability,
            mean=np.zeros(32, dtype=np.float64),
            scalar_c=np.float64(scalar_c),
            query_publication=np.array(
                publication_map[sid]
            ),
            donor_publications=donors
        )

    bank = v1.HistoricalBank.load(bank_path)

    assert bank.query_publication == publication_map[sid]

    assert bank.query_publication not in (
        bank.donor_publications
    )

    assert np.allclose(bank.mean, 0)

    assert np.array_equal(
        bank.residual,
        residual
    )

    assert np.array_equal(
        bank.availability,
        availability
    )

    assert bank.scalar_c == scalar_c

asset_hashes["external_banks"] = {
    sid: sha256_file(banks / f"{sid}.npz")
    for sid in ids
}

provenance = {
    "version": version,
    "method": "Frozen Adaptive HSA v1",
    "development_fingerprint": fingerprint,
    "cohort": "external_public_reconstruction",
    "screens": ids,
    "publications": publication_map,
    "seeds": SEEDS,
    "posterior_draws": DRAWS,
    "posterior_seeds": POSTERIOR_SEEDS,
    "arms": ARMS,
    "candidate_universe": len(universe),
    "budget_per_campaign": 1000,
    "hyperparameter_changes": False,
    "historical_bank_refitted": False,
    "device": DEVICE,
    "new_campaigns": 300,
    "previous_campaigns": 600,
    "asset_hashes": asset_hashes,
    "embedding_hashes": embedding_hashes,
    "analysis_plan": {
        "primary_cohort": "external_only",
        "primary_metric": "publication_weighted_recall",
        "secondary_cohort": "combined_900",
        "comparisons": COMPARISONS,
        "multiple_comparison_correction": "Holm",
        "paired_test": "exact_publication_sign_flip",
        "bootstrap_repetitions": BOOTSTRAP_REPS
    },
    "limitations": [
        "Public-data reconstructions, not exact frozen team targets.",
        "Wilson has six additional source genes.",
        "Nguyen has three additional source genes.",
        "Samelson has seven additional genes and one additional hit.",
        "Schukken excluded because target definitions differ.",
        "Newly generated compatible description embeddings.",
        "Random warm starts rather than genuine LLM proposals.",
        "Combined analysis is secondary and includes prior results."
    ]
}

(out / "provenance.json").write_text(
    json.dumps(provenance, indent=2)
)

preflight.to_csv(
    out / "external_screen_verification.csv",
    index=False
)

print("Results directory:", out, flush=True)


# ============================================================
# 8. MATCHED RANDOM WARM STARTS
# ============================================================

all_warm = {}

for seed in SEEDS:

    all_warm[str(seed)] = {}

    for sid in ids:

        rng_seed = int(
            hashlib.sha256(
                f"validation-v1|{sid}|{seed}".encode()
            ).hexdigest()[:8],
            16
        )

        rng = np.random.default_rng(rng_seed)

        selected = rng.choice(
            universe,
            size=300,
            replace=False
        ).tolist()

        assert len(set(selected)) == 300

        all_warm[str(seed)][sid] = [
            selected[:100],
            selected[100:200],
            selected[200:300]
        ]

(out / "matched_warm_starts.json").write_text(
    json.dumps(all_warm, indent=2)
)

print("Matched warm starts prepared.")


# ============================================================
# 9. CONTROL BOTH HSA POSTERIOR DRAWS
# ============================================================

OriginalRecipient = original.Recipient

assert OriginalRecipient is v1.Recipient

active_draw = 0
draw_instances = []


class ControlledRecipient(OriginalRecipient):

    def __init__(
        self,
        arm,
        source,
        state,
        bank,
        screen_id,
        draw=0
    ):

        assert draw == 0

        super().__init__(
            arm,
            source,
            state,
            bank,
            screen_id,
            draw=active_draw
        )

        assert self.draw == active_draw

        draw_instances.append({
            "screen": str(screen_id),
            "draw": self.draw
        })

    def predict(
        self,
        observations,
        candidates,
        task_context=None
    ):

        assert self.draw == active_draw

        return super().predict(
            observations,
            candidates,
            task_context
        )


original.Recipient = ControlledRecipient
v1.Recipient = ControlledRecipient


# ============================================================
# 10. RUN 300 EXTERNAL CAMPAIGNS
# ============================================================

rows = []
audits = []
done = 0

TOTAL = (
    len(ids)
    * len(SEEDS)
    * len(DRAWS)
    * len(ARMS)
)

assert TOTAL == 300


def save_progress():

    pd.DataFrame(rows).to_csv(
        out / "external_results.csv",
        index=False
    )

    pd.DataFrame(audits).to_csv(
        out / "external_weight_history.csv",
        index=False
    )


for draw in DRAWS:

    active_draw = draw

    for seed in SEEDS:

        print(
            f"\n===== DRAW {draw} | SEED {seed} =====",
            flush=True
        )

        for i, sid in enumerate(ids, 1):

            rec = screen_by[sid]

            rounds = all_warm[str(seed)][sid]

            print(
                f"\nScreen {i}/{len(ids)}: {sid}",
                flush=True
            )

            for arm in ARMS:

                saved = completed / (
                    f"draw{draw}_seed{seed}_{sid}_{arm}.json"
                )

                if saved.exists():

                    payload = json.loads(
                        saved.read_text()
                    )

                    row = payload["row"]
                    audit = payload["audit"]

                    print("Reusing:", arm, flush=True)

                else:

                    before = len(draw_instances)

                    if arm == "HSA":

                        row = original.run_arm(
                            rec=rec,
                            universe=universe,
                            rounds=rounds,
                            checkpoint=args.checkpoint,
                            bank_dir=banks,
                            arm="HSA",
                            device=DEVICE,
                            protocol="handoff",
                            atlas=None
                        )

                        row["final_hsa_weight"] = 1.0

                        audit = []

                    else:

                        row, audit = v1.run_extension(
                            rec=rec,
                            universe=universe,
                            warm_rounds=rounds,
                            checkpoint=args.checkpoint,
                            bank_dir=banks,
                            device=DEVICE,
                            arm=arm,
                            original=original
                        )

                    assert len(draw_instances) == before + 1

                    assert draw_instances[-1] == {
                        "screen": sid,
                        "draw": draw
                    }

                    row["seed"] = seed

                    row["posterior_draw"] = draw

                    row["publication"] = publication_map[sid]

                    row["cohort"] = (
                        "external_public_reconstruction"
                    )

                    row["warm_start"] = (
                        "matched_random_300"
                    )

                    for entry in audit:

                        entry["seed"] = seed
                        entry["posterior_draw"] = draw

                    assert row["picks"] == 1000

                    assert len(json.loads(
                        row["round_cumulative_hits"]
                    )) == 10

                    tmp = saved.with_suffix(".tmp")

                    tmp.write_text(
                        json.dumps({
                            "row": row,
                            "audit": audit
                        }, indent=2)
                    )

                    tmp.replace(saved)

                assert row["screen"] == sid
                assert row["seed"] == seed
                assert row["posterior_draw"] == draw
                assert row["arm"] == arm
                assert row["picks"] == 1000

                assert row["publication"] == (
                    publication_map[sid]
                )

                assert 0 <= row["hits"] <= row["total_hits"]

                rows.append(row)
                audits.extend(audit)

                done += 1

                save_progress()

                print(
                    f"[{done}/{TOTAL}] "
                    f"{arm:15s} "
                    f"hits={row['hits']:4d} | "
                    f"recall={row['recall']:.4f} | "
                    f"measured={row['n_measured']} | "
                    f"weight={row['final_hsa_weight']:.3f}",
                    flush=True
                )


# ============================================================
# 11. VERIFY ALL EXTERNAL CAMPAIGNS
# ============================================================

external = pd.DataFrame(rows)

assert len(external) == 300

assert not external.duplicated([
    "screen",
    "seed",
    "posterior_draw",
    "arm"
]).any()

assert external.groupby("arm")["picks"].sum().eq(
    100000
).all()

for (sid, seed), group in external.groupby(
    ["screen", "seed"]
):

    assert len(group) == 6

    curves = [
        json.loads(x)[:3]
        for x in group["round_cumulative_hits"]
    ]

    assert all(
        curve == curves[0]
        for curve in curves
    ), f"Warm-start mismatch: {sid}/{seed}"

external["measured_hit_rate"] = (
    external["hits"] / external["n_measured"]
)

external["measured_coverage"] = (
    external["n_measured"] / external["picks"]
)

external.to_csv(
    out / "external_results.csv",
    index=False
)

combined = pd.concat(
    [previous, external],
    ignore_index=True
)

assert len(combined) == 900
assert combined["screen"].nunique() == 30
assert combined["publication"].nunique() == 16

assert not combined.duplicated([
    "screen",
    "seed",
    "posterior_draw",
    "arm"
]).any()

assert combined.groupby("arm")["picks"].sum().eq(
    300000
).all()

combined.to_csv(
    out / "combined_900_campaigns.csv",
    index=False
)

print("\nAll 900 campaigns verified.")


# ============================================================
# 12. METHOD SUMMARIES
# ============================================================

def summarize(data):

    summary = data.groupby("arm").agg(
        screens=("screen", "nunique"),
        publications=("publication", "nunique"),
        campaigns=("hits", "size"),
        total_hits=("hits", "sum"),
        mean_hits=("hits", "mean"),
        mean_recall=("recall", "mean"),
        mean_ef=("ef", "mean"),
        measured=("n_measured", "sum"),
        picks=("picks", "sum")
    )

    publication_recall = (
        data.groupby([
            "publication",
            "screen",
            "arm"
        ])["recall"]
        .mean()
        .groupby(["publication", "arm"])
        .mean()
        .unstack()
        .mean()
    )

    summary["publication_weighted_recall"] = (
        publication_recall
    )

    summary["hits_delta_vs_HSA"] = (
        summary["total_hits"]
        - summary.loc["HSA", "total_hits"]
    )

    summary["recall_delta_vs_HSA_pp"] = (
        summary["mean_recall"]
        - summary.loc["HSA", "mean_recall"]
    ) * 100

    summary["publication_recall_delta_vs_HSA_pp"] = (
        summary["publication_weighted_recall"]
        - summary.loc[
            "HSA",
            "publication_weighted_recall"
        ]
    ) * 100

    summary["measured_hit_rate"] = (
        summary["total_hits"]
        / summary["measured"]
    )

    summary["coverage"] = (
        summary["measured"] / summary["picks"]
    )

    return summary


analyses = [
    ("external_only", external),
    ("benchmark_only", previous),
    ("combined_900", combined)
]

for label, data in analyses:

    summary = summarize(data)

    summary.to_csv(
        out / f"{label}_method_summary.csv"
    )

    print(
        f"\n===== {label.upper()} METHOD SUMMARY ====="
    )

    print(
        summary.round(4).to_string()
    )


# ============================================================
# 13. EXACT PUBLICATION-CLUSTERED SIGN-FLIP TEST
# ============================================================

def exact_sign_flip(values):

    values = np.asarray(
        values,
        dtype=float
    )

    observed = abs(values.sum())

    extreme = 0
    count = 0

    for signs in itertools.product(
        [-1, 1],
        repeat=len(values)
    ):

        statistic = abs(
            np.dot(values, signs)
        )

        extreme += int(
            statistic >= observed - 1e-12 * len(values)
        )

        count += 1

    return extreme / count


def holm_adjust(pvalues):

    pvalues = np.asarray(
        pvalues,
        dtype=float
    )

    order = np.argsort(pvalues)

    ranked = pvalues[order]

    adjusted = np.minimum(
        1.0,
        np.maximum.accumulate(
            (len(ranked) - np.arange(len(ranked)))
            * ranked
        )
    )

    result = np.empty_like(adjusted)

    result[order] = adjusted

    return result


# ============================================================
# 14. PUBLICATION-WEIGHTED STATISTICAL ANALYSIS
# ============================================================

def analyze(data, a, b, label):

    index = [
        "screen",
        "publication",
        "seed",
        "posterior_draw"
    ]

    recall = data.pivot(
        index=index,
        columns="arm",
        values="recall"
    )

    hits = data.pivot(
        index=index,
        columns="arm",
        values="hits"
    )

    assert not recall.isna().any().any()

    delta = (
        recall[a] - recall[b]
    ) * 100

    screen_delta = delta.groupby(
        level=["screen", "publication"]
    ).mean()

    publication_delta = screen_delta.groupby(
        level="publication"
    ).mean()

    publication_sum = screen_delta.groupby(
        level="publication"
    ).sum()

    publication_count = screen_delta.groupby(
        level="publication"
    ).size()

    values = publication_delta.to_numpy()

    rng = np.random.default_rng(52341)

    sampled = rng.integers(
        0,
        len(values),
        size=(BOOTSTRAP_REPS, len(values))
    )

    publication_boot = (
        values[sampled].mean(axis=1)
    )

    screen_boot = (
        publication_sum.to_numpy()[sampled].sum(axis=1)
        /
        publication_count.to_numpy()[sampled].sum(axis=1)
    )

    pub_ci = np.quantile(
        publication_boot,
        [0.025, 0.975]
    )

    screen_ci = np.quantile(
        screen_boot,
        [0.025, 0.975]
    )

    loo = []

    for pub in publication_delta.index:

        kept = publication_delta.drop(pub)

        loo.append(
            float(kept.mean())
        )

    return {
        "analysis": label,
        "method_a": a,
        "method_b": b,
        "screens": len(screen_delta),
        "publications": len(values),
        "total_additional_hits": int(
            (hits[a] - hits[b]).sum()
        ),
        "screen_weighted_recall_delta_pp": float(
            screen_delta.mean()
        ),
        "publication_weighted_recall_delta_pp": float(
            publication_delta.mean()
        ),
        "screen_wins": int(
            (screen_delta > 1e-12).sum()
        ),
        "screen_ties": int(
            (screen_delta.abs() <= 1e-12).sum()
        ),
        "screen_losses": int(
            (screen_delta < -1e-12).sum()
        ),
        "publication_wins": int(
            (publication_delta > 1e-12).sum()
        ),
        "publication_ties": int(
            (publication_delta.abs() <= 1e-12).sum()
        ),
        "publication_losses": int(
            (publication_delta < -1e-12).sum()
        ),
        "p_screen_weighted_clustered": exact_sign_flip(
            publication_sum.to_numpy()
        ),
        "p_publication_weighted": exact_sign_flip(values),
        "publication_ci_lower_pp": float(pub_ci[0]),
        "publication_ci_upper_pp": float(pub_ci[1]),
        "screen_ci_lower_pp": float(screen_ci[0]),
        "screen_ci_upper_pp": float(screen_ci[1]),
        "leave_one_publication_out_min_pp": min(loo),
        "leave_one_publication_out_max_pp": max(loo)
    }


stats = []

for label, data in analyses:

    for a, b in COMPARISONS:

        stats.append(
            analyze(data, a, b, label)
        )

stats_df = pd.DataFrame(stats)

stats_df["p_publication_holm"] = (
    stats_df.groupby("analysis")[
        "p_publication_weighted"
    ].transform(holm_adjust)
)

stats_df["p_screen_clustered_holm"] = (
    stats_df.groupby("analysis")[
        "p_screen_weighted_clustered"
    ].transform(holm_adjust)
)

stats_df["publication_significant_adjusted"] = (
    stats_df["p_publication_holm"] < 0.05
)

stats_df.to_csv(
    out / "external_robustness_statistics.csv",
    index=False
)

print("\n===== PUBLICATION-CLUSTERED STATISTICS =====")

columns = [
    "analysis",
    "method_a",
    "method_b",
    "total_additional_hits",
    "screen_weighted_recall_delta_pp",
    "publication_weighted_recall_delta_pp",
    "p_publication_weighted",
    "p_publication_holm",
    "p_screen_clustered_holm",
    "publication_ci_lower_pp",
    "publication_ci_upper_pp",
    "publication_significant_adjusted"
]

print(
    stats_df[columns]
    .round(4)
    .to_string(index=False)
)


# ============================================================
# 15. PUBLICATION-LEVEL COMPARISONS
# ============================================================

for label, data in analyses:

    publication_means = (
        data.groupby([
            "publication",
            "screen",
            "arm"
        ])["recall"]
        .mean()
        .groupby(["publication", "arm"])
        .mean()
        .unstack()
    )

    publication_means["Adaptive_minus_HSA_pp"] = (
        publication_means["AdaptiveHSA"]
        - publication_means["HSA"]
    ) * 100

    publication_means["Adaptive_minus_Fixed_pp"] = (
        publication_means["AdaptiveHSA"]
        - publication_means["FixedBlend"]
    ) * 100

    publication_means.to_csv(
        out / f"{label}_publication_comparison.csv"
    )

    print(
        f"\n===== {label.upper()} PUBLICATIONS ====="
    )

    print(
        publication_means.round(4).to_string()
    )


# ============================================================
# 16. SEED AND POSTERIOR ROBUSTNESS
# ============================================================

seed_summary = external.groupby([
    "posterior_draw",
    "seed",
    "arm"
]).agg(
    total_hits=("hits", "sum"),
    mean_recall=("recall", "mean")
)

seed_hits = seed_summary["total_hits"].unstack()
seed_recall = seed_summary["mean_recall"].unstack()

seed_hits["Adaptive_minus_HSA_hits"] = (
    seed_hits["AdaptiveHSA"]
    - seed_hits["HSA"]
)

seed_hits["Adaptive_minus_Fixed_hits"] = (
    seed_hits["AdaptiveHSA"]
    - seed_hits["FixedBlend"]
)

seed_hits["Adaptive_minus_HSA_pp"] = (
    seed_recall["AdaptiveHSA"]
    - seed_recall["HSA"]
) * 100

seed_hits["Adaptive_minus_Fixed_pp"] = (
    seed_recall["AdaptiveHSA"]
    - seed_recall["FixedBlend"]
) * 100

seed_hits.to_csv(
    out / "external_seed_draw_comparison.csv"
)

print("\n===== EXTERNAL SEED / DRAW COMPARISON =====")

print(
    seed_hits.round(4).to_string()
)

print("\nEXTERNAL ROBUSTNESS EXPERIMENT COMPLETE")
print("Previous campaigns: 600")
print("New campaigns: 300")
print("Total campaigns: 900")
print("Distinct biological screens: 30")
print("Distinct publications: 16")
print("Datasets rebuilt: 0")
print("Historical models refitted: 0")
print("Additional API calls required: 0")
print("Results saved to:", out)
