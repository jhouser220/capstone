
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

POSTERIOR_DRAW = 1

POSTERIOR_SEED = 2026101702

DEVICE = "cpu"

BOOTSTRAP_REPS = 50000

parser = argparse.ArgumentParser()

parser.add_argument("--v1", required=True, type=Path)
parser.add_argument("--runner", required=True, type=Path)
parser.add_argument("--warm", required=True, type=Path)
parser.add_argument("--checkpoint", required=True, type=Path)
parser.add_argument("--validation", required=True, type=Path)
parser.add_argument("--robustness", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)

args = parser.parse_args()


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

print("Frozen Adaptive HSA parameters verified.")


# ============================================================
# 3. SWITCH TO ODYSSEUS'S SECOND POSTERIOR DRAW
# ============================================================

# Both existing runners instantiate Recipient with draw=0.
# Override only that constructor argument.
#
# No modification to:
# - historical banks
# - AssayFormer checkpoint
# - adaptive weighting
# - acquisition policy
# - warm starts

OriginalRecipient = original.Recipient

assert OriginalRecipient is v1.Recipient

draw_instances = []


class DrawOneRecipient(OriginalRecipient):

    def __init__(
        self,
        arm,
        source,
        state,
        bank,
        screen_id,
        draw=0
    ):

        assert draw == 0, (
            "Unexpected change to original runner."
        )

        super().__init__(
            arm,
            source,
            state,
            bank,
            screen_id,
            draw=POSTERIOR_DRAW
        )

        assert self.draw == 1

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

        assert self.draw == POSTERIOR_DRAW

        return super().predict(
            observations,
            candidates,
            task_context
        )


original.Recipient = DrawOneRecipient
v1.Recipient = DrawOneRecipient

print("HSA posterior draw:", POSTERIOR_DRAW)
print("Pinned posterior seed:", POSTERIOR_SEED)


# ============================================================
# 4. LOAD COMPLETED DRAW-0 EXPERIMENT
# ============================================================

DRAW0_FILE = (
    args.robustness / "robustness_results.csv"
)

DRAW0_WEIGHT_FILE = (
    args.robustness / "robustness_weight_history.csv"
)

WARM_FILE = (
    args.robustness / "matched_warm_starts.json"
)

BANKS = args.validation / "banks"

assert DRAW0_FILE.exists()
assert DRAW0_WEIGHT_FILE.exists()
assert WARM_FILE.exists()
assert BANKS.exists()

draw0 = pd.read_csv(
    DRAW0_FILE,
    dtype={
        "screen": str,
        "publication": str
    }
)

draw0["posterior_draw"] = 0

assert len(draw0) == 300

assert draw0.groupby("arm")["hits"].sum().to_dict() == {
    "AdaptiveHSA": 28696,
    "FixedBlend": 28680,
    "HSA": 28381
}

assert not draw0.duplicated(
    ["screen", "seed", "arm"]
).any()

all_warm = json.loads(
    WARM_FILE.read_text()
)

assert set(all_warm) == {
    str(seed) for seed in SEEDS
}

ids = sorted(all_warm["0"])

assert len(ids) == 20

publication_map = (
    draw0[["screen", "publication"]]
    .drop_duplicates()
    .set_index("screen")["publication"]
    .to_dict()
)

assert len(set(publication_map.values())) == 10

print("Reusing all 300 draw-0 campaigns.")


# ============================================================
# 5. LOAD IDENTICAL DATA AND HISTORICAL BANKS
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


def sha256_file(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as f:

        for block in iter(
            lambda: f.read(2**20),
            b""
        ):

            h.update(block)

    return h.hexdigest()


asset_hashes = {
    "checkpoint": sha256_file(
        args.checkpoint / "model_last.pt"
    ),
    "draw0_results": sha256_file(DRAW0_FILE),
    "draw0_weights": sha256_file(DRAW0_WEIGHT_FILE),
    "warm_starts": sha256_file(WARM_FILE),
    "banks": {}
}

previous_provenance = json.loads(
    (args.robustness / "provenance.json").read_text()
)

previous_assets = previous_provenance["asset_hashes"]

assert previous_provenance["hsa_posterior_draw"] == 0

assert (
    asset_hashes["checkpoint"]
    == previous_assets["checkpoint"]
), "Checkpoint changed."

for sid in ids:

    bank_path = BANKS / f"{sid}.npz"

    bank = v1.HistoricalBank.load(bank_path)

    assert bank.query_publication == publication_map[sid]

    assert (
        bank.query_publication
        not in bank.donor_publications
    )

    assert np.allclose(bank.mean, 0)

    asset_hashes["banks"][sid] = sha256_file(bank_path)

    assert (
        asset_hashes["banks"][sid]
        == previous_assets["banks"][sid]
    ), f"Historical bank changed: {sid}"

    original.cached_description(screen_by[sid])

    for seed in SEEDS:

        rounds = all_warm[str(seed)][sid]

        assert len(rounds) == 3

        assert all(
            len(batch) == 100
            for batch in rounds
        )

        flat = [
            gene
            for batch in rounds
            for gene in batch
        ]

        assert len(set(flat)) == 300

        assert set(flat).issubset(set(universe))

print("Identical checkpoint and historical banks verified.")
print("Identical warm starts loaded.")


# ============================================================
# 6. PREPARE VERSIONED OUTPUT
# ============================================================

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

print("\nOutput directory:", out)

(out / "provenance.json").write_text(
    json.dumps({
        "method": "Frozen Adaptive HSA v1",
        "development_fingerprint": fingerprint,
        "draw0_fingerprint": args.robustness.name,
        "posterior_draw": POSTERIOR_DRAW,
        "posterior_seed": POSTERIOR_SEED,
        "seeds": SEEDS,
        "screens": ids,
        "publications": publication_map,
        "arms": ARMS,
        "device": DEVICE,
        "reused_campaigns": 300,
        "additional_campaigns": 300,
        "hyperparameter_changes": False,
        "asset_hashes": asset_hashes
    }, indent=2)
)

(out / "matched_warm_starts.json").write_text(
    json.dumps(all_warm, indent=2)
)

draw1_rows = []
draw1_audits = []

done = 0


# ============================================================
# 7. RUN THE 300 DRAW-1 CAMPAIGNS
# ============================================================

for seed in SEEDS:

    print(
        f"\n========== POSTERIOR DRAW 1 | SEED {seed} ==========",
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
                / f"draw1_seed{seed}_{sid}_{arm}.json"
            )

            if saved.exists():

                data = json.loads(saved.read_text())

                row = data["row"]
                audit = data["audit"]

                print("Reusing:", arm, flush=True)

            else:

                before = len(draw_instances)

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

                # Verify that the requested posterior draw
                # was actually instantiated.

                assert len(draw_instances) == before + 1

                assert draw_instances[-1] == {
                    "screen": sid,
                    "draw": 1
                }

                row["seed"] = seed
                row["posterior_draw"] = 1
                row["publication"] = publication_map[sid]
                row["cohort"] = "paper_validation"
                row["warm_start"] = "matched_random_300"

                for entry in audit:

                    entry["seed"] = seed
                    entry["posterior_draw"] = 1

                assert row["picks"] == 1000

                prior = draw0[
                    (draw0["screen"] == sid)
                    & (draw0["seed"] == seed)
                    & (draw0["arm"] == arm)
                ]

                assert len(prior) == 1

                prior = prior.iloc[0]

                old_curve = json.loads(
                    prior["round_cumulative_hits"]
                )

                new_curve = json.loads(
                    row["round_cumulative_hits"]
                )

                assert len(new_curve) == 10

                assert new_curve[:3] == old_curve[:3], (
                    f"Warm-start mismatch: {sid}, seed {seed}"
                )

                tmp = saved.with_suffix(".tmp")

                tmp.write_text(json.dumps({
                    "row": row,
                    "audit": audit
                }, indent=2))

                tmp.replace(saved)

            assert row["posterior_draw"] == 1
            assert row["screen"] == sid
            assert row["seed"] == seed
            assert row["arm"] == arm
            assert row["picks"] == 1000

            draw1_rows.append(row)
            draw1_audits.extend(audit)

            done += 1

            pd.DataFrame(draw1_rows).to_csv(
                out / "draw1_results.csv",
                index=False
            )

            pd.DataFrame(draw1_audits).to_csv(
                out / "draw1_weight_history.csv",
                index=False
            )

            print(
                f"[{done}/300] "
                f"{arm:15s} "
                f"hits={row['hits']:4d} | "
                f"recall={row['recall']:.4f} | "
                f"weight={row['final_hsa_weight']:.3f}",
                flush=True
            )


# ============================================================
# 8. COMBINE BOTH POSTERIOR DRAWS
# ============================================================

draw1 = pd.DataFrame(draw1_rows)

assert len(draw1) == 300

df = pd.concat(
    [draw0, draw1],
    ignore_index=True
)

assert len(df) == 600

assert not df.duplicated([
    "screen",
    "seed",
    "posterior_draw",
    "arm"
]).any()

assert df.groupby("arm")["picks"].sum().eq(
    200000
).all()

for (sid, seed), group in df.groupby(
    ["screen", "seed"]
):

    assert len(group) == 6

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
    out / "combined_600_campaigns.csv",
    index=False
)

draw0_audits = pd.read_csv(
    DRAW0_WEIGHT_FILE,
    dtype={"screen": str}
)

draw0_audits["posterior_draw"] = 0

combined_audits = pd.concat([
    draw0_audits,
    pd.DataFrame(draw1_audits)
], ignore_index=True)

combined_audits.to_csv(
    out / "combined_weight_history.csv",
    index=False
)

print("\nAll 600 campaigns verified.")


# ============================================================
# 9. METHOD-LEVEL RESULTS
# ============================================================

def method_summary(data):

    summary = data.groupby("arm").agg(
        screens=("screen", "nunique"),
        seeds=("seed", "nunique"),
        draws=("posterior_draw", "nunique"),
        campaigns=("hits", "size"),
        total_hits=("hits", "sum"),
        mean_hits=("hits", "mean"),
        mean_recall=("recall", "mean"),
        mean_ef=("ef", "mean"),
        measured=("n_measured", "sum"),
        picks=("picks", "sum")
    )

    summary["measured_hit_rate"] = (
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

    return summary


for label, data in [
    ("draw0", draw0),
    ("draw1", draw1),
    ("combined", df)
]:

    summary = method_summary(data)

    print(
        f"\n===== {label.upper()} METHOD SUMMARY ====="
    )

    print(
        summary.round(4).to_string()
    )

    summary.to_csv(
        out / f"{label}_method_summary.csv"
    )


# ============================================================
# 10. COMPARE EACH SEED AND POSTERIOR DRAW
# ============================================================

grouped = df.groupby([
    "posterior_draw",
    "seed",
    "arm"
]).agg(
    total_hits=("hits", "sum"),
    mean_recall=("recall", "mean")
).reset_index()

hits = grouped.pivot(
    index=["posterior_draw", "seed"],
    columns="arm",
    values="total_hits"
)

recall = grouped.pivot(
    index=["posterior_draw", "seed"],
    columns="arm",
    values="mean_recall"
)

seed_draw_comparison = hits.copy()

seed_draw_comparison["Adaptive_minus_HSA_hits"] = (
    hits["AdaptiveHSA"] - hits["HSA"]
)

seed_draw_comparison["Adaptive_minus_Fixed_hits"] = (
    hits["AdaptiveHSA"] - hits["FixedBlend"]
)

seed_draw_comparison["Adaptive_minus_HSA_pp"] = (
    recall["AdaptiveHSA"] - recall["HSA"]
) * 100

seed_draw_comparison["Adaptive_minus_Fixed_pp"] = (
    recall["AdaptiveHSA"] - recall["FixedBlend"]
) * 100

print("\n===== SEED AND POSTERIOR DRAW COMPARISON =====")

print(
    seed_draw_comparison.round(4).to_string()
)

seed_draw_comparison.to_csv(
    out / "seed_draw_comparison.csv"
)


# ============================================================
# 11. PUBLICATION-CLUSTERED STATISTICS
#
# Average seeds AND posterior draws within screens.
# Then average related screens within publications.
#
# 600 campaigns are not 600 independent experiments.
# ============================================================

def exact_sign_flip(values):

    values = np.asarray(
        values,
        dtype=float
    )

    observed = abs(values.mean())

    extreme = 0
    count = 0

    for signs in itertools.product(
        [-1, 1],
        repeat=len(values)
    ):

        stat = abs(
            np.mean(
                values * np.asarray(signs)
            )
        )

        extreme += int(
            stat >= observed - 1e-12
        )

        count += 1

    return extreme / count


def analyze(data, a, b, label):

    paired = data.pivot(
        index=[
            "screen",
            "publication",
            "seed",
            "posterior_draw"
        ],
        columns="arm",
        values="recall"
    )

    delta = (
        paired[a] - paired[b]
    ) * 100

    screen_delta = delta.groupby(
        level=["screen", "publication"]
    ).mean()

    publication_delta = screen_delta.groupby(
        level="publication"
    ).mean()

    pub_sum = screen_delta.groupby(
        level="publication"
    ).sum()

    pub_count = screen_delta.groupby(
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
        pub_sum.to_numpy()[sampled].sum(axis=1)
        /
        pub_count.to_numpy()[sampled].sum(axis=1)
    )

    pub_ci = np.quantile(
        pub_boot,
        [0.025, 0.975]
    )

    screen_ci = np.quantile(
        screen_boot,
        [0.025, 0.975]
    )

    loo = []

    for pub in publication_delta.index:

        kept = screen_delta[
            screen_delta.index.get_level_values(
                "publication"
            ) != pub
        ]

        loo.append(float(kept.mean()))

    hit_table = data.pivot(
        index=[
            "screen",
            "publication",
            "seed",
            "posterior_draw"
        ],
        columns="arm",
        values="hits"
    )

    hit_delta = hit_table[a] - hit_table[b]

    return {
        "analysis": label,
        "method_a": a,
        "method_b": b,
        "publications": len(values),
        "screens": len(screen_delta),
        "seeds": data["seed"].nunique(),
        "posterior_draws":
            data["posterior_draw"].nunique(),
        "total_additional_hits":
            int(hit_delta.sum()),
        "screen_weighted_recall_delta_pp":
            float(screen_delta.mean()),
        "publication_weighted_recall_delta_pp":
            float(publication_delta.mean()),
        "screen_wins":
            int((screen_delta > 1e-12).sum()),
        "screen_ties":
            int((screen_delta.abs() <= 1e-12).sum()),
        "screen_losses":
            int((screen_delta < -1e-12).sum()),
        "p_screen_weighted_clustered":
            exact_sign_flip(pub_sum.to_numpy()),
        "p_publication_weighted":
            exact_sign_flip(values),
        "publication_ci_lower_pp":
            float(pub_ci[0]),
        "publication_ci_upper_pp":
            float(pub_ci[1]),
        "screen_ci_lower_pp":
            float(screen_ci[0]),
        "screen_ci_upper_pp":
            float(screen_ci[1]),
        "leave_one_publication_out_min_pp":
            min(loo),
        "leave_one_publication_out_max_pp":
            max(loo),
        "positive_after_every_publication_exclusion":
            bool(min(loo) > 0)
    }


comparisons = [
    ("AdaptiveHSA", "HSA"),
    ("AdaptiveHSA", "FixedBlend"),
    ("FixedBlend", "HSA")
]

stats = []

analyses = [
    ("draw0_only", draw0),
    ("draw1_only", draw1),
    ("both_draws", df),
    (
        "both_draws_four_new_seeds",
        df[df["seed"] != 0]
    )
]

for label, data in analyses:

    for a, b in comparisons:

        stats.append(
            analyze(data, a, b, label)
        )

stats_df = pd.DataFrame(stats)


# ============================================================
# 12. MULTIPLE-COMPARISON SENSITIVITY
#
# Holm-adjust the three pairwise publication-weighted
# p-values within each reported analysis.
# ============================================================

def holm_adjust(pvalues):

    pvalues = np.asarray(
        pvalues,
        dtype=float
    )

    order = np.argsort(pvalues)

    ranked = pvalues[order]

    adjusted = np.maximum.accumulate(
        (len(ranked) - np.arange(len(ranked)))
        * ranked
    )

    adjusted = np.minimum(
        adjusted,
        1.0
    )

    result = np.empty_like(adjusted)

    result[order] = adjusted

    return result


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

stats_df.to_csv(
    out / "posterior_robustness_statistics.csv",
    index=False
)

display_columns = [
    "analysis",
    "method_a",
    "method_b",
    "total_additional_hits",
    "screen_weighted_recall_delta_pp",
    "publication_weighted_recall_delta_pp",
    "p_screen_weighted_clustered",
    "p_publication_weighted",
    "p_publication_holm",
    "publication_ci_lower_pp",
    "publication_ci_upper_pp"
]

print("\n===== POSTERIOR ROBUSTNESS STATISTICS =====")

print(
    stats_df[display_columns]
    .round(4)
    .to_string(index=False)
)


# ============================================================
# 13. PUBLICATION-LEVEL RESULTS
# ============================================================

screen_means = df.groupby([
    "screen",
    "publication",
    "arm"
])["recall"].mean()

publication_means = (
    screen_means.groupby(
        level=["publication", "arm"]
    ).mean().unstack()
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
    out / "publication_comparison.csv"
)

print("\n===== PUBLICATION COMPARISON =====")

print(
    publication_means.round(4).to_string()
)

print("\nPOSTERIOR ROBUSTNESS EXPERIMENT COMPLETE")
print("Existing campaigns: 300")
print("New campaigns: 300")
print("Total campaigns: 600")
print("Results saved to:", out)
