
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

FIXED_WEIGHT = 0.25
NEW_ARM = "Fixed_25"

DEVICE = "cpu"
BOOTSTRAP_REPS = 50000

parser = argparse.ArgumentParser()

for name in [
    "v1",
    "runner",
    "warm",
    "checkpoint",
    "previous",
    "external_results",
    "external_data",
    "external_preflight",
    "validation",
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
# 2. VERIFY FROZEN ADAPTIVE HSA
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

print("Frozen Adaptive HSA verified.", flush=True)


# ============================================================
# 3. REUSE ALL 900 COMPLETED CAMPAIGNS
# ============================================================

baseline_file = (
    args.external_results
    / "combined_900_campaigns.csv"
)

baseline = pd.read_csv(
    baseline_file,
    dtype={
        "screen": str,
        "publication": str
    }
)

assert len(baseline) == 900
assert baseline["screen"].nunique() == 30
assert baseline["publication"].nunique() == 16

assert baseline.groupby("arm")["hits"].sum().to_dict() == {
    "HSA": 80804,
    "FixedBlend": 81693,
    "AdaptiveHSA": 81741
}

KEYS = [
    "screen",
    "seed",
    "posterior_draw",
    "arm"
]

assert not baseline.duplicated(KEYS).any()

assert baseline.groupby("arm")["picks"].sum().eq(
    300000
).all()

reference = baseline.set_index(KEYS)

benchmark_prov = json.loads(
    (args.previous / "provenance.json").read_text()
)

external_prov = json.loads(
    (
        args.external_results
        / "provenance.json"
    ).read_text()
)

checkpoint_hash = sha256_file(
    args.checkpoint / "model_last.pt"
)

assert checkpoint_hash == (
    benchmark_prov["asset_hashes"]["checkpoint"]
)

assert checkpoint_hash == (
    external_prov["asset_hashes"]["checkpoint"]
)

assert checkpoint_hash == (
    "c5a58d77c43916cd1261410cc0085fc458"
    "77dd7888db09aed9022002738d39f4"
)

print("All 900 previous campaigns verified.")
print("Identical checkpoint verified.")


# ============================================================
# 4. LOAD MATCHED BIOLOGICAL SCREENS
# ============================================================

validation_screens = load_screens(
    target_set="paper_validation"
)

external_screen_file = (
    args.external_data
    / "external10_public_rebuild.pkl"
)

assert sha256_file(external_screen_file) == (
    external_prov["asset_hashes"]["external_screens"]
)

with external_screen_file.open("rb") as f:
    external_screens = pickle.load(f)

assert len(validation_screens) == 20
assert len(external_screens) == 10

validation_by = {
    s.dataset_name: s
    for s in validation_screens
}

external_by = {
    s.dataset_name: s
    for s in external_screens
}

assert set(validation_by).isdisjoint(
    set(external_by)
)

screen_by = {
    **validation_by,
    **external_by
}

ids = sorted(screen_by)

assert len(ids) == 30
assert set(ids) == set(baseline["screen"])

publication_map = (
    baseline[["screen", "publication"]]
    .drop_duplicates()
    .set_index("screen")["publication"]
    .to_dict()
)

assert len(publication_map) == 30
assert len(set(publication_map.values())) == 16

cohort_map = {
    sid: (
        "paper_validation"
        if sid in validation_by
        else "external_public_reconstruction"
    )
    for sid in ids
}


# ============================================================
# 5. PRESERVE THE CANDIDATE UNIVERSE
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

universe_hash = hashlib.sha256(
    "\n".join(universe).encode()
).hexdigest()

assert universe_hash == (
    external_prov["asset_hashes"]["candidate_universe"]
)

universe_set = set(universe)

print("Frozen candidate universe:", len(universe))


# ============================================================
# 6. REUSE EXACT MATCHED WARM STARTS
# ============================================================

validation_warm_file = (
    args.previous
    / "matched_warm_starts.json"
)

external_warm_file = (
    args.external_results
    / "matched_warm_starts.json"
)

validation_warm = json.loads(
    validation_warm_file.read_text()
)

external_warm = json.loads(
    external_warm_file.read_text()
)

all_warm = {}

for seed in SEEDS:

    key = str(seed)

    assert set(validation_warm[key]) == set(
        validation_by
    )

    assert set(external_warm[key]) == set(
        external_by
    )

    all_warm[key] = {
        **validation_warm[key],
        **external_warm[key]
    }

    for sid in ids:

        rounds = all_warm[key][sid]

        assert len(rounds) == 3

        assert all(
            len(batch) == 100
            for batch in rounds
        )

        flat = [
            g for batch in rounds
            for g in batch
        ]

        assert len(set(flat)) == 300
        assert set(flat).issubset(universe_set)

        # Verify against the original deterministic
        # random-start generation rule.

        rng_seed = int(
            hashlib.sha256(
                f"validation-v1|{sid}|{seed}".encode()
            ).hexdigest()[:8],
            16
        )

        expected = np.random.default_rng(
            rng_seed
        ).choice(
            universe,
            size=300,
            replace=False
        ).tolist()

        assert flat == expected

print("All 150 matched warm starts verified.")


# ============================================================
# 7. VERIFY HISTORICAL BANKS AND EMBEDDINGS
# ============================================================

VALIDATION_BANKS = (
    args.validation / "banks"
)

EXTERNAL_BANKS = (
    args.external_results / "banks"
)

bank_dirs = {}
bank_hashes = {}
embedding_hashes = {}

embedding_file = (
    args.external_preflight
    / "external_description_embeddings.npz"
)

assert sha256_file(embedding_file) == (
    external_prov["asset_hashes"]["external_embeddings"]
)

with np.load(
    embedding_file,
    allow_pickle=False
) as ext_embeddings:

    for sid in ids:

        bank_dir = (
            VALIDATION_BANKS
            if sid in validation_by
            else EXTERNAL_BANKS
        )

        bank_dirs[sid] = bank_dir

        bank_path = bank_dir / f"{sid}.npz"

        assert bank_path.exists(), bank_path

        bank = v1.HistoricalBank.load(bank_path)

        assert bank.query_publication == (
            publication_map[sid]
        )

        assert bank.query_publication not in (
            bank.donor_publications
        )

        assert np.allclose(bank.mean, 0)

        assert universe_set.issubset(
            set(bank.genes)
        )

        actual_hash = sha256_file(bank_path)

        if sid in validation_by:

            expected_hash = (
                benchmark_prov["asset_hashes"]
                ["banks"][sid]
            )

        else:

            expected_hash = (
                external_prov["asset_hashes"]
                ["external_banks"][sid]
            )

        assert actual_hash == expected_hash, sid

        bank_hashes[sid] = actual_hash

        desc = original.cached_description(
            screen_by[sid]
        )

        assert desc.shape == (1536,)
        assert np.isfinite(desc).all()
        assert np.linalg.norm(desc) > 0

        if sid in external_by:

            assert np.array_equal(
                desc,
                ext_embeddings[sid]
            )

        embedding_hashes[sid] = hashlib.sha256(
            desc.tobytes()
        ).hexdigest()

        ref = reference.loc[
            (sid, 0, 0, "AdaptiveHSA")
        ]

        assert screen_by[sid].total_hits == (
            ref["total_hits"]
        )

        assert screen_by[sid].num_genes == (
            ref["n_genes"]
        )

print("All 30 historical banks verified.")
print("All 30 description embeddings verified.")


# ============================================================
# 8. VERSIONED OUTPUT AND ANALYSIS PLAN
# ============================================================

asset_hashes = {
    "checkpoint": checkpoint_hash,
    "baseline": sha256_file(baseline_file),
    "external_screens": sha256_file(
        external_screen_file
    ),
    "validation_warm": sha256_file(
        validation_warm_file
    ),
    "external_warm": sha256_file(
        external_warm_file
    ),
    "candidate_universe": universe_hash,
    "banks": bank_hashes,
    "embeddings": embedding_hashes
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

provenance = {
    "version": version,
    "development_fingerprint": fingerprint,
    "method": "Fixed percentile-rank blending",
    "fixed_hsa_weight": FIXED_WEIGHT,
    "fixed_assayformer_weight": 1 - FIXED_WEIGHT,
    "adaptive_hyperparameters_changed": False,
    "previous_campaigns": 900,
    "new_campaigns": 300,
    "screens": ids,
    "publications": publication_map,
    "seeds": SEEDS,
    "posterior_draws": DRAWS,
    "posterior_seeds": POSTERIOR_SEEDS,
    "device": DEVICE,
    "asset_hashes": asset_hashes,
    "analysis_plan": {
        "primary_comparison": "AdaptiveHSA vs Fixed_25",
        "primary_cohort": "combined_1200",
        "primary_metric": "publication_weighted_recall",
        "secondary_cohorts": [
            "benchmark_only",
            "external_only"
        ],
        "test": "two-sided exact publication sign flip",
        "bootstrap_repetitions": BOOTSTRAP_REPS,
        "interpretation": "follow-up sensitivity evaluation"
    },
    "limitations": [
        "Fixed 25% selected using development recall.",
        "Evaluation cohorts previously examined for other contrasts.",
        "Not independent prospective confirmation.",
        "External targets are public-data reconstructions.",
        "Repeated campaigns are not independent biological screens.",
        "Random warm starts rather than genuine LLM proposals."
    ]
}

(out / "provenance.json").write_text(
    json.dumps(provenance, indent=2)
)

(out / "matched_warm_starts.json").write_text(
    json.dumps(all_warm, indent=2)
)

print("Results directory:", out, flush=True)


# ============================================================
# 9. CONTROL POSTERIOR DRAWS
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
# 10. RUN ONLY THE NEW FIXED-25 CAMPAIGNS
# ============================================================

rows = []
audits = []

TOTAL = len(ids) * len(SEEDS) * len(DRAWS)

assert TOTAL == 300

done = 0

for draw in DRAWS:

    active_draw = draw

    for seed in SEEDS:

        print(
            f"\n===== DRAW {draw} | SEED {seed} =====",
            flush=True
        )

        for sid in ids:

            saved = completed / (
                f"draw{draw}_seed{seed}_{sid}_Fixed25.json"
            )

            if saved.exists():

                payload = json.loads(
                    saved.read_text()
                )

                row = payload["row"]
                audit = payload["audit"]

            else:

                before = len(draw_instances)

                old_weight = v1.INITIAL_HSA_WEIGHT

                try:

                    # Change only the fixed comparator's
                    # constant blending weight.

                    v1.INITIAL_HSA_WEIGHT = FIXED_WEIGHT

                    row, audit = v1.run_extension(
                        rec=screen_by[sid],
                        universe=universe,
                        warm_rounds=all_warm[str(seed)][sid],
                        checkpoint=args.checkpoint,
                        bank_dir=bank_dirs[sid],
                        device=DEVICE,
                        arm="FixedBlend",
                        original=original
                    )

                finally:

                    v1.INITIAL_HSA_WEIGHT = old_weight

                assert len(draw_instances) == before + 1

                assert draw_instances[-1] == {
                    "screen": sid,
                    "draw": draw
                }

                row["arm"] = NEW_ARM
                row["seed"] = seed
                row["posterior_draw"] = draw
                row["publication"] = publication_map[sid]
                row["cohort"] = cohort_map[sid]
                row["warm_start"] = "matched_random_300"

                for entry in audit:

                    entry["arm"] = NEW_ARM
                    entry["seed"] = seed
                    entry["posterior_draw"] = draw

                    assert np.isclose(
                        entry["hsa_weight"],
                        FIXED_WEIGHT
                    )

                    assert not entry["weight_updated"]

                assert np.isclose(
                    row["final_hsa_weight"],
                    FIXED_WEIGHT
                )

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
            assert row["arm"] == NEW_ARM
            assert row["picks"] == 1000

            assert np.isclose(
                row["final_hsa_weight"],
                FIXED_WEIGHT
            )

            ref = reference.loc[
                (sid, seed, draw, "AdaptiveHSA")
            ]

            assert row["picks"] == ref["picks"]

            assert row["total_hits"] == ref["total_hits"]

            curve = json.loads(
                row["round_cumulative_hits"]
            )

            ref_curve = json.loads(
                ref["round_cumulative_hits"]
            )

            assert len(curve) == 10
            assert curve[:3] == ref_curve[:3]

            assert 0 <= row["hits"] <= row["total_hits"]

            rows.append(row)
            audits.extend(audit)

            done += 1

            pd.DataFrame(rows).to_csv(
                out / "fixed25_results.csv",
                index=False
            )

            pd.DataFrame(audits).to_csv(
                out / "fixed25_weight_history.csv",
                index=False
            )

            print(
                f"[{done}/{TOTAL}] "
                f"{sid:34s} "
                f"Fixed25={row['hits']:4d} | "
                f"Adaptive={int(ref['hits']):4d} | "
                f"Delta={int(ref['hits'])-row['hits']:+d}",
                flush=True
            )


# ============================================================
# 11. COMBINE ALL 1200 CAMPAIGNS
# ============================================================

new = pd.DataFrame(rows)

assert len(new) == 300
assert not new.duplicated(KEYS).any()

assert new["picks"].sum() == 300000

assert v1.INITIAL_HSA_WEIGHT == 0.75

new["measured_hit_rate"] = (
    new["hits"] / new["n_measured"]
)

new["measured_coverage"] = (
    new["n_measured"] / new["picks"]
)

new.to_csv(
    out / "fixed25_results.csv",
    index=False
)

combined = pd.concat(
    [baseline, new],
    ignore_index=True
)

assert len(combined) == 1200
assert combined["screen"].nunique() == 30
assert combined["publication"].nunique() == 16

assert not combined.duplicated(KEYS).any()

assert combined.groupby("arm")["picks"].sum().eq(
    300000
).all()

assert combined.groupby("arm").size().eq(
    300
).all()

for key, group in combined.groupby([
    "screen",
    "seed",
    "posterior_draw"
]):

    assert len(group) == 4

    curves = [
        json.loads(x)[:3]
        for x in group["round_cumulative_hits"]
    ]

    assert all(
        curve == curves[0]
        for curve in curves
    )

combined.to_csv(
    out / "combined_1200_campaigns.csv",
    index=False
)

print("\nAll 1200 campaigns verified.")


# ============================================================
# 12. SEPARATE AND COMBINED RESULTS
# ============================================================

analyses = [
    ("combined_1200", combined),
    (
        "benchmark_only",
        combined[
            combined["screen"].isin(validation_by)
        ]
    ),
    (
        "external_only",
        combined[
            combined["screen"].isin(external_by)
        ]
    )
]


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

    pub_recall = (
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
        pub_recall
    )

    summary["mean_recall_pct"] = (
        summary["mean_recall"] * 100
    )

    summary["publication_recall_pct"] = (
        summary["publication_weighted_recall"] * 100
    )

    summary["delta_hits_vs_adaptive"] = (
        summary["total_hits"]
        - summary.loc["AdaptiveHSA", "total_hits"]
    )

    summary["delta_recall_vs_adaptive_pp"] = (
        summary["mean_recall"]
        - summary.loc["AdaptiveHSA", "mean_recall"]
    ) * 100

    summary["delta_pub_recall_vs_adaptive_pp"] = (
        summary["publication_weighted_recall"]
        - summary.loc[
            "AdaptiveHSA",
            "publication_weighted_recall"
        ]
    ) * 100

    return summary


for label, data in analyses:

    summary = summarize(data)

    summary.to_csv(
        out / f"{label}_method_summary.csv"
    )

    print(f"\n===== {label.upper()} =====")

    print(
        summary.round(4).to_string()
    )


# ============================================================
# 13. PAIRED PUBLICATION-CLUSTERED STATISTICS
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

        stat = abs(
            np.dot(values, signs)
        )

        extreme += int(
            stat >= observed - 1e-12 * len(values)
        )

        count += 1

    return extreme / count


def analyze(data, label):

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
        recall["AdaptiveHSA"]
        - recall["Fixed_25"]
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

    pub_boot = values[sampled].mean(axis=1)

    screen_boot = (
        publication_sum.to_numpy()[sampled].sum(axis=1)
        /
        publication_count.to_numpy()[sampled].sum(axis=1)
    )

    pub_ci = np.quantile(
        pub_boot,
        [0.025, 0.975]
    )

    screen_ci = np.quantile(
        screen_boot,
        [0.025, 0.975]
    )

    return {
        "analysis": label,
        "screens": len(screen_delta),
        "publications": len(values),
        "adaptive_additional_hits": int(
            (
                hits["AdaptiveHSA"]
                - hits["Fixed_25"]
            ).sum()
        ),
        "adaptive_screen_recall_delta_pp": float(
            screen_delta.mean()
        ),
        "adaptive_publication_recall_delta_pp": float(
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
        "p_publication_weighted": exact_sign_flip(
            values
        ),
        "p_screen_weighted_clustered": exact_sign_flip(
            publication_sum.to_numpy()
        ),
        "publication_ci_lower_pp": float(pub_ci[0]),
        "publication_ci_upper_pp": float(pub_ci[1]),
        "screen_ci_lower_pp": float(screen_ci[0]),
        "screen_ci_upper_pp": float(screen_ci[1])
    }


stats = pd.DataFrame([
    analyze(data, label)
    for label, data in analyses
])


# Holm sensitivity across the three reported cohort tests.
# The primary test remains the combined publication contrast.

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


stats["p_publication_holm_across_cohorts"] = (
    holm_adjust(
        stats["p_publication_weighted"]
    )
)

stats["p_screen_holm_across_cohorts"] = (
    holm_adjust(
        stats["p_screen_weighted_clustered"]
    )
)

stats.to_csv(
    out / "adaptive_vs_fixed25_statistics.csv",
    index=False
)

print("\n===== ADAPTIVE VS FIXED 25% =====")

print(
    stats.round(4).to_string(index=False)
)


# ============================================================
# 14. PUBLICATION AND SCREEN DIAGNOSTICS
# ============================================================

for label, data in analyses:

    screen_means = (
        data.groupby([
            "publication",
            "screen",
            "arm"
        ])["recall"]
        .mean()
        .unstack()
    )

    screen_means["Adaptive_minus_Fixed25_pp"] = (
        screen_means["AdaptiveHSA"]
        - screen_means["Fixed_25"]
    ) * 100

    screen_means.to_csv(
        out / f"{label}_screen_comparison.csv"
    )

    publication_means = (
        screen_means
        .groupby(level="publication")
        .mean()
    )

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
# 15. SEED AND DRAW ROBUSTNESS
# ============================================================

for label, data in analyses:

    grouped = data.groupby([
        "posterior_draw",
        "seed",
        "arm"
    ]).agg(
        total_hits=("hits", "sum"),
        mean_recall=("recall", "mean")
    )

    hits = grouped["total_hits"].unstack()

    recall = grouped["mean_recall"].unstack()

    hits["Adaptive_minus_Fixed25_hits"] = (
        hits["AdaptiveHSA"] - hits["Fixed_25"]
    )

    hits["Adaptive_minus_Fixed25_pp"] = (
        recall["AdaptiveHSA"] - recall["Fixed_25"]
    ) * 100

    hits.to_csv(
        out / f"{label}_seed_draw_comparison.csv"
    )

    print(
        f"\n===== {label.upper()} SEED/DRAW ====="
    )

    print(
        hits.round(4).to_string()
    )


print("\nFINAL FIXED-WEIGHT EVALUATION COMPLETE")
print("Previous campaigns reused: 900")
print("New fixed-weight campaigns: 300")
print("Total robustness campaigns: 1200")
print("Distinct biological screens: 30")
print("Distinct publications: 16")
print("Adaptive parameters changed: False")
print("Additional paid API calls: 0")
print("Results saved to:", out)
