
import argparse
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

from assaybench.data.screens import gene_universe
from assayloop.tasks.screen_sets import load_screens


# ============================================================
# 1. CONFIGURATION
# ============================================================

SEEDS = [0, 1, 2, 3, 4]

ARMS = [
    "HSA",
    "FixedBlend",
    "AdaptiveHSA"
]

DEVICE = "cpu"

BOOTSTRAP_REPS = 50000

parser = argparse.ArgumentParser()

parser.add_argument("--v1", required=True, type=Path)
parser.add_argument("--runner", required=True, type=Path)
parser.add_argument("--warm", required=True, type=Path)
parser.add_argument("--checkpoint", required=True, type=Path)
parser.add_argument("--validation", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)

args = parser.parse_args()


# ============================================================
# 2. VERIFY ORIGINAL ADAPTIVE HSA V1
# ============================================================

fingerprint = hashlib.sha256(
    args.v1.read_bytes()
    + args.runner.read_bytes()
    + args.warm.read_bytes()
).hexdigest()[:12]

assert fingerprint == "aef47288107b", (
    "Original Adaptive HSA v1 has changed."
)

spec = importlib.util.spec_from_file_location(
    "adaptive_hsa_v1",
    args.v1
)

v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)

original = v1.load_original_runner(args.runner)

# Explicitly verify frozen parameters.

assert v1.INITIAL_HSA_WEIGHT == 0.75
assert v1.MIN_HSA_WEIGHT == 0.10
assert v1.MAX_HSA_WEIGHT == 0.90
assert v1.LEARNING_RATE == 2.0
assert v1.SUPPORT_SHRINKAGE == 10.0

print("Frozen Adaptive HSA v1 verified.", flush=True)


# ============================================================
# 3. LOAD COMPLETED VALIDATION EXPERIMENT
# ============================================================

BASELINE_FILE = (
    args.validation / "validation_results.csv"
)

WEIGHTS_FILE = (
    args.validation / "validation_weight_history.csv"
)

WARM_FILE = (
    args.validation / "validation_warm_starts.json"
)

BANKS = args.validation / "banks"

assert BASELINE_FILE.exists()
assert WEIGHTS_FILE.exists()
assert WARM_FILE.exists()
assert BANKS.exists()

baseline = pd.read_csv(
    BASELINE_FILE,
    dtype={"screen": str, "publication": str}
)

baseline_weights = pd.read_csv(
    WEIGHTS_FILE,
    dtype={"screen": str}
)

original_warm = json.loads(
    WARM_FILE.read_text()
)

assert len(baseline) == 80
assert baseline["screen"].nunique() == 20

assert baseline.groupby("arm")["hits"].sum().to_dict() == {
    "AdaptiveHSA": 5760,
    "AssayFormer": 5304,
    "FixedBlend": 5756,
    "HSA": 5705
}

assert baseline.groupby("arm")["picks"].sum().eq(
    20000
).all()

baseline = baseline[
    baseline["arm"].isin(ARMS)
].copy()

baseline["seed"] = 0

assert len(baseline) == 60

publication_map = (
    baseline[["screen", "publication"]]
    .drop_duplicates()
    .set_index("screen")["publication"]
    .to_dict()
)

ids = sorted(original_warm)

assert len(ids) == 20
assert len(set(publication_map.values())) == 10

print("Reusing 60 completed seed-0 campaigns.")


# ============================================================
# 4. LOAD FROZEN DATASETS AND CANDIDATE UNIVERSE
# ============================================================

validation_screens = load_screens(
    target_set="paper_validation"
)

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

screen_by = {
    s.dataset_name: s
    for s in validation_screens
}

assert set(ids) == set(screen_by)

# Verify existing historical banks.
# No new historical models are fitted.

for sid in ids:

    bank_path = BANKS / f"{sid}.npz"

    assert bank_path.exists(), (
        f"Missing historical bank: {sid}"
    )

    bank = v1.HistoricalBank.load(bank_path)

    assert bank.query_publication == publication_map[sid]

    assert (
        bank.query_publication
        not in bank.donor_publications
    )

    assert set(universe).issubset(
        set(bank.genes)
    )

    assert np.allclose(bank.mean, 0)

    # Verify the cached embedding exists.
    # This refuses remote embedding generation.

    original.cached_description(screen_by[sid])

print("All validation assets verified.")


# ============================================================
# 5. MATCHED RANDOM WARM STARTS
# ============================================================

def make_warm_start(sid, seed):

    # Preserve the exact original seed-generation
    # convention used in the validation experiment.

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

    return [
        selected[:100],
        selected[100:200],
        selected[200:300]
    ]


all_warm = {}

for seed in SEEDS:

    all_warm[str(seed)] = {}

    for sid in ids:

        rounds = make_warm_start(sid, seed)

        assert len(rounds) == 3

        assert all(
            len(batch) == 100
            for batch in rounds
        )

        assert len(set(
            gene
            for batch in rounds
            for gene in batch
        )) == 300

        all_warm[str(seed)][sid] = rounds

# Confirm that seed 0 exactly reproduces the
# original saved starting genes, including order.

for sid in ids:

    assert (
        all_warm["0"][sid]
        == original_warm[sid]
    ), f"Original seed-0 mismatch: {sid}"

print("All five matched warm starts prepared.")


# ============================================================
# 6. CREATE VERSIONED OUTPUT DIRECTORY
# ============================================================

def sha256_file(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as f:

        for chunk in iter(
            lambda: f.read(2**20),
            b""
        ):

            h.update(chunk)

    return h.hexdigest()


asset_hashes = {
    "checkpoint": sha256_file(
        args.checkpoint / "model_last.pt"
    ),
    "banks": {
        sid: sha256_file(BANKS / f"{sid}.npz")
        for sid in ids
    },
    "baseline": sha256_file(BASELINE_FILE),
    "baseline_weights": sha256_file(WEIGHTS_FILE),
    "warm_starts": sha256_file(WARM_FILE)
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
out.mkdir(parents=True, exist_ok=True)

completed = out / "completed_arms"
completed.mkdir(exist_ok=True)

(out / "matched_warm_starts.json").write_text(
    json.dumps(all_warm, indent=2)
)

provenance = {
    "method": "Frozen Adaptive HSA v1",
    "development_fingerprint": fingerprint,
    "validation_fingerprint": args.validation.name,
    "version": version,
    "seeds": SEEDS,
    "arms": ARMS,
    "screens": ids,
    "publications": publication_map,
    "candidate_universe": len(universe),
    "batch_size": 100,
    "rounds": 10,
    "device": DEVICE,
    "hsa_posterior_draw": 0,
    "hyperparameter_changes": False,
    "reused_campaigns": 60,
    "additional_campaigns": 240,
    "asset_hashes": asset_hashes,
    "bootstrap_repetitions": BOOTSTRAP_REPS
}

(out / "provenance.json").write_text(
    json.dumps(provenance, indent=2)
)

print("\nResults directory:", out)
print("Additional campaigns required: 240")


# ============================================================
# 7. REUSE COMPLETED SEED-0 RESULTS
# ============================================================

rows = baseline.to_dict("records")

audits = baseline_weights[
    baseline_weights["arm"].isin(ARMS)
].copy()

audits["seed"] = 0

all_audits = audits.to_dict("records")


def save_progress():

    pd.DataFrame(rows).to_csv(
        out / "robustness_results.csv",
        index=False
    )

    pd.DataFrame(all_audits).to_csv(
        out / "robustness_weight_history.csv",
        index=False
    )


save_progress()


# ============================================================
# 8. RUN FOUR ADDITIONAL SEEDS
# ============================================================

done = 0

for seed in SEEDS[1:]:

    print(
        f"\n========== SEED {seed} ==========",
        flush=True
    )

    for i, sid in enumerate(ids, 1):

        rec = screen_by[sid]

        rounds = all_warm[str(seed)][sid]

        print(
            f"\nSeed {seed} | Screen {i}/20: {sid}",
            flush=True
        )

        for arm in ARMS:

            saved = (
                completed
                / f"seed_{seed}_{sid}_{arm}.json"
            )

            if saved.exists():

                cached = json.loads(
                    saved.read_text()
                )

                row = cached["row"]
                audit = cached["audit"]

                print("Reusing:", arm, flush=True)

            else:

                if arm == "HSA":

                    row = original.run_arm(
                        rec=rec,
                        universe=universe,
                        rounds=rounds,
                        checkpoint=args.checkpoint,
                        bank_dir=BANKS,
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
                        bank_dir=BANKS,
                        device=DEVICE,
                        arm=arm,
                        original=original
                    )

                row["seed"] = seed
                row["publication"] = publication_map[sid]
                row["cohort"] = "paper_validation"
                row["warm_start"] = "matched_random_300"

                for entry in audit:

                    entry["seed"] = seed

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
            assert row["arm"] == arm
            assert row["seed"] == seed
            assert row["picks"] == 1000

            rows.append(row)
            all_audits.extend(audit)

            done += 1

            save_progress()

            print(
                f"[{done}/240] "
                f"{arm:15s} "
                f"hits={row['hits']:4d} | "
                f"recall={row['recall']:.4f} | "
                f"measured={row['n_measured']} | "
                f"weight={row['final_hsa_weight']:.3f}",
                flush=True
            )


# ============================================================
# 9. VERIFY COMPLETED EXPERIMENT
# ============================================================

df = pd.DataFrame(rows)

assert len(df) == 300

assert not df.duplicated(
    ["screen", "seed", "arm"]
).any()

assert df.groupby("arm")["picks"].sum().eq(
    100000
).all()

for (sid, seed), group in df.groupby(
    ["screen", "seed"]
):

    assert len(group) == 3

    assert set(group["arm"]) == set(ARMS)

    assert group["picks"].eq(1000).all()

    curves = [
        json.loads(curve)[:3]
        for curve in group["round_cumulative_hits"]
    ]

    assert all(
        curve == curves[0]
        for curve in curves
    ), f"Warm-start mismatch: {sid}, seed {seed}"

df["measured_hit_rate"] = (
    df["hits"] / df["n_measured"]
)

df["measured_coverage"] = (
    df["n_measured"] / df["picks"]
)

df.to_csv(
    out / "robustness_results.csv",
    index=False
)

print("\nAll 300 campaigns verified.")


# ============================================================
# 10. OVERALL METHOD COMPARISON
# ============================================================

summary = df.groupby("arm").agg(
    screens=("screen", "nunique"),
    seeds=("seed", "nunique"),
    campaigns=("hits", "size"),
    total_hits=("hits", "sum"),
    mean_hits=("hits", "mean"),
    mean_recall=("recall", "mean"),
    mean_ef=("ef", "mean"),
    measured=("n_measured", "sum"),
    picks=("picks", "sum")
)

summary["pooled_measured_hit_rate"] = (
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

print("\n===== OVERALL METHOD SUMMARY =====")
print(summary.round(4).to_string())

summary.to_csv(
    out / "method_summary.csv"
)


# ============================================================
# 11. SEED-LEVEL ROBUSTNESS
# ============================================================

seed_summary = df.groupby(
    ["seed", "arm"]
).agg(
    total_hits=("hits", "sum"),
    mean_recall=("recall", "mean"),
    mean_ef=("ef", "mean")
).reset_index()

seed_hits = seed_summary.pivot(
    index="seed",
    columns="arm",
    values="total_hits"
)

seed_recall = seed_summary.pivot(
    index="seed",
    columns="arm",
    values="mean_recall"
)

seed_comparison = seed_hits.copy()

seed_comparison["Adaptive_minus_HSA_hits"] = (
    seed_hits["AdaptiveHSA"]
    - seed_hits["HSA"]
)

seed_comparison["Adaptive_minus_Fixed_hits"] = (
    seed_hits["AdaptiveHSA"]
    - seed_hits["FixedBlend"]
)

seed_comparison["Adaptive_minus_HSA_recall_pp"] = (
    seed_recall["AdaptiveHSA"]
    - seed_recall["HSA"]
) * 100

seed_comparison["Adaptive_minus_Fixed_recall_pp"] = (
    seed_recall["AdaptiveHSA"]
    - seed_recall["FixedBlend"]
) * 100

print("\n===== SEED-LEVEL RESULTS =====")
print(seed_comparison.round(4).to_string())

for comparator in ["HSA", "Fixed"]:

    column = (
        f"Adaptive_minus_{comparator}_recall_pp"
    )

    wins = int(
        (seed_comparison[column] > 0).sum()
    )

    print(
        f"Adaptive recall wins vs {comparator}: "
        f"{wins}/5 seeds"
    )

seed_comparison.to_csv(
    out / "seed_comparison.csv"
)


# ============================================================
# 12. SCREEN-LEVEL RESULTS AVERAGED ACROSS SEEDS
# ============================================================

screen_summary = df.groupby(
    ["screen", "publication", "arm"]
).agg(
    mean_hits=("hits", "mean"),
    hit_std=("hits", "std"),
    mean_recall=("recall", "mean"),
    recall_std=("recall", "std")
).reset_index()

screen_recall = screen_summary.pivot(
    index=["screen", "publication"],
    columns="arm",
    values="mean_recall"
)

screen_comparison = screen_recall.copy()

screen_comparison["Adaptive_minus_HSA_pp"] = (
    screen_recall["AdaptiveHSA"]
    - screen_recall["HSA"]
) * 100

screen_comparison["Adaptive_minus_Fixed_pp"] = (
    screen_recall["AdaptiveHSA"]
    - screen_recall["FixedBlend"]
) * 100

print("\n===== SCREEN-LEVEL MEAN RECALL =====")
print(screen_comparison.round(4).to_string())

screen_summary.to_csv(
    out / "screen_summary.csv",
    index=False
)

screen_comparison.to_csv(
    out / "screen_comparison.csv"
)


# ============================================================
# 13. PUBLICATION-CLUSTERED STATISTICAL TESTS
#
# Repeated seeds and related screens are NOT
# treated as independent biological observations.
#
# Step 1: average across seeds within each screen.
# Step 2: average related screens within publication.
# Step 3: test paired publication-level differences.
# ============================================================

def exact_sign_flip(values):

    values = np.asarray(values, dtype=float)

    observed = abs(values.mean())

    extreme = 0
    total = 0

    for signs in itertools.product(
        [-1, 1],
        repeat=len(values)
    ):

        statistic = abs(
            np.mean(
                values * np.asarray(signs)
            )
        )

        if statistic >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def analyze_comparison(data, method_a, method_b, label):

    paired = data.pivot(
        index=["screen", "publication", "seed"],
        columns="arm",
        values="recall"
    )

    delta = (
        paired[method_a]
        - paired[method_b]
    ) * 100

    # First average repeated seeds.

    screen_delta = delta.groupby(
        level=["screen", "publication"]
    ).mean()

    # Then group by independent publication cluster.

    publication_delta = screen_delta.groupby(
        level="publication"
    ).mean()

    pub_sum = screen_delta.groupby(
        level="publication"
    ).sum()

    pub_count = screen_delta.groupby(
        level="publication"
    ).size()

    pub_values = publication_delta.to_numpy()

    p_equal_publications = exact_sign_flip(
        pub_values
    )

    # Screen-weighted clustered sign-flip.
    # All related screens receive the same sign.

    p_equal_screens = exact_sign_flip(
        pub_sum.to_numpy()
    )

    # Publication-cluster bootstrap.

    rng = np.random.default_rng(52341)

    n_publications = len(pub_values)

    sampled = rng.integers(
        0,
        n_publications,
        size=(
            BOOTSTRAP_REPS,
            n_publications
        )
    )

    bootstrap_pub = (
        pub_values[sampled].mean(axis=1)
    )

    bootstrap_screen = (
        pub_sum.to_numpy()[sampled].sum(axis=1)
        /
        pub_count.to_numpy()[sampled].sum(axis=1)
    )

    ci_pub = np.quantile(
        bootstrap_pub,
        [0.025, 0.975]
    )

    ci_screen = np.quantile(
        bootstrap_screen,
        [0.025, 0.975]
    )

    # Leave one publication out.

    loo = []

    for publication in publication_delta.index:

        retained = screen_delta[
            screen_delta.index.get_level_values(
                "publication"
            ) != publication
        ]

        loo.append(
            float(retained.mean())
        )

    hits = data.pivot(
        index=["screen", "publication", "seed"],
        columns="arm",
        values="hits"
    )

    hit_delta = (
        hits[method_a]
        - hits[method_b]
    )

    return {
        "analysis": label,
        "method_a": method_a,
        "method_b": method_b,
        "screens": len(screen_delta),
        "publications": n_publications,
        "seeds": data["seed"].nunique(),
        "total_additional_hits": int(
            hit_delta.sum()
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
        "p_screen_weighted_clustered": float(
            p_equal_screens
        ),
        "p_publication_weighted": float(
            p_equal_publications
        ),
        "screen_weighted_ci_lower_pp": float(
            ci_screen[0]
        ),
        "screen_weighted_ci_upper_pp": float(
            ci_screen[1]
        ),
        "publication_weighted_ci_lower_pp": float(
            ci_pub[0]
        ),
        "publication_weighted_ci_upper_pp": float(
            ci_pub[1]
        ),
        "leave_one_publication_out_min_pp": min(loo),
        "leave_one_publication_out_max_pp": max(loo),
        "positive_after_every_publication_exclusion":
            bool(min(loo) > 0)
    }


comparisons = [
    ("AdaptiveHSA", "HSA"),
    ("AdaptiveHSA", "FixedBlend"),
    ("FixedBlend", "HSA")
]

statistics = []

# Primary robustness summary: all five seeds.

for a, b in comparisons:

    statistics.append(
        analyze_comparison(
            df,
            a,
            b,
            "all_five_seeds"
        )
    )

# Sensitivity analysis using only the four new seeds.
# Seed 0 was previously examined.

new_seed_df = df[
    df["seed"] != 0
].copy()

for a, b in comparisons:

    statistics.append(
        analyze_comparison(
            new_seed_df,
            a,
            b,
            "four_new_seeds_only"
        )
    )

stats_df = pd.DataFrame(statistics)

stats_df.to_csv(
    out / "statistical_robustness.csv",
    index=False
)

print("\n===== PUBLICATION-CLUSTERED STATISTICS =====")

display_columns = [
    "analysis",
    "method_a",
    "method_b",
    "total_additional_hits",
    "screen_weighted_recall_delta_pp",
    "publication_weighted_recall_delta_pp",
    "p_screen_weighted_clustered",
    "p_publication_weighted",
    "publication_weighted_ci_lower_pp",
    "publication_weighted_ci_upper_pp"
]

print(
    stats_df[display_columns]
    .round(4)
    .to_string(index=False)
)


# ============================================================
# 14. SAVE PUBLICATION-LEVEL COMPARISONS
# ============================================================

publication_summary = screen_summary.groupby(
    ["publication", "arm"]
)["mean_recall"].mean().unstack()

publication_summary["Adaptive_minus_HSA_pp"] = (
    publication_summary["AdaptiveHSA"]
    - publication_summary["HSA"]
) * 100

publication_summary["Adaptive_minus_Fixed_pp"] = (
    publication_summary["AdaptiveHSA"]
    - publication_summary["FixedBlend"]
) * 100

publication_summary.to_csv(
    out / "publication_comparison.csv"
)

print("\n===== PUBLICATION-LEVEL RESULTS =====")

print(
    publication_summary
    .round(4)
    .to_string()
)

print("\nROBUSTNESS EXPERIMENT COMPLETE")
print("Total campaigns: 300")
print("New campaigns: 240")
print("Results saved to:", out)
