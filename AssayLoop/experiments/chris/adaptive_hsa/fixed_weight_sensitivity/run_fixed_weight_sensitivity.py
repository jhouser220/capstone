
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import yaml

from assaybench.data.screens import gene_universe
from assaybench.data.screen_sets import manifest_path
from assayloop.tasks.screen_sets import load_screens

(
    v1_path,
    original_path,
    warm_path,
    checkpoint,
    banks,
    baseline_file,
    output_root
) = map(Path, sys.argv[1:])

# ============================================================
# 1. VERIFY FROZEN V1
# ============================================================

fingerprint = hashlib.sha256(
    v1_path.read_bytes()
    + original_path.read_bytes()
    + warm_path.read_bytes()
).hexdigest()[:12]

assert fingerprint == "aef47288107b"

spec = importlib.util.spec_from_file_location(
    "adaptive_hsa_v1",
    v1_path
)

v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)

original = v1.load_original_runner(original_path)

assert v1.INITIAL_HSA_WEIGHT == 0.75
assert v1.MIN_HSA_WEIGHT == 0.10
assert v1.MAX_HSA_WEIGHT == 0.90
assert v1.LEARNING_RATE == 2.0
assert v1.SUPPORT_SHRINKAGE == 10.0

DEVICE = (
    "cuda" if torch.cuda.is_available()
    else "cpu"
)

print("Frozen Adaptive HSA verified.")
print("Device:", DEVICE)

# ============================================================
# 2. ORIGINAL DEVELOPMENT RESULTS
# ============================================================

baseline = pd.read_csv(
    baseline_file,
    dtype={"screen": str}
)

assert len(baseline) == 60

assert baseline.groupby("arm")["hits"].sum().to_dict() == {
    "AssayFormer": 1374,
    "HSA": 1509,
    "FixedBlend": 1541,
    "AdaptiveHSA": 1552
}

assert not baseline.duplicated(
    ["screen", "arm"]
).any()

reference = baseline.set_index(
    ["screen", "arm"]
)

warm = json.loads(warm_path.read_text())

ids = sorted(warm)

assert len(ids) == 15

# ============================================================
# 3. MATCHED SCREENS, BANKS AND CANDIDATE UNIVERSE
# ============================================================

screens = load_screens(
    target_set="paper_test"
)

screen_by = {
    s.dataset_name: s for s in screens
}

universe = sorted(
    gene_universe(
        screens,
        min_screen_freq=2
    )
)

assert len(universe) == 21147

manifest = yaml.safe_load(
    Path(
        manifest_path("assayloop-test")
    ).read_text()
)

publication_map = {
    str(s["dataset_name"]): str(s["source_id"])
    for s in manifest["screens"]
}

for sid in ids:

    assert sid in screen_by

    bank_path = banks / f"{sid}.npz"

    assert bank_path.exists()

    bank = v1.HistoricalBank.load(bank_path)

    assert (
        publication_map[sid]
        not in bank.donor_publications
    )

    original.cached_description(
        screen_by[sid]
    )

    assert len(warm[sid]) == 3

    assert (
        sum(len(batch) for batch in warm[sid])
        + 700
        == reference.loc[
            (sid, "AdaptiveHSA"), "picks"
        ]
    )


def sha256_file(path):

    h = hashlib.sha256()

    with Path(path).open("rb") as f:

        for block in iter(
            lambda: f.read(2**20),
            b""
        ):
            h.update(block)

    return h.hexdigest()


checkpoint_hash = sha256_file(
    checkpoint / "model_last.pt"
)

assert checkpoint_hash == (
    "c5a58d77c43916cd1261410cc0085fc458"
    "77dd7888db09aed9022002738d39f4"
)

asset_hashes = {
    "checkpoint": checkpoint_hash,
    "baseline": sha256_file(baseline_file),
    "warm_starts": sha256_file(warm_path),
    "banks": {
        sid: sha256_file(banks / f"{sid}.npz")
        for sid in ids
    },
    "candidate_universe": hashlib.sha256(
        "\n".join(universe).encode()
    ).hexdigest()
}

version = hashlib.sha256(
    Path(__file__).read_bytes()
    + fingerprint.encode()
    + DEVICE.encode()
    + json.dumps(
        asset_hashes,
        sort_keys=True
    ).encode()
).hexdigest()[:12]

out = output_root / version
out.mkdir(parents=True, exist_ok=True)

completed = out / "completed_arms"
completed.mkdir(exist_ok=True)

print("Development screens:", len(ids))
print("Candidate universe:", len(universe))
print("Results directory:", out)

# ============================================================
# 4. SINGLE CAMPAIGN
# ============================================================

def run_campaign(sid, label, weight, adaptive=False):

    saved = completed / f"{sid}_{label}.json"

    if saved.exists():

        payload = json.loads(saved.read_text())
        row = payload["row"]

    else:

        old_weight = v1.INITIAL_HSA_WEIGHT

        try:

            # Only the fixed comparator's weight changes.
            # Adaptive HSA always starts at its original 0.75.

            v1.INITIAL_HSA_WEIGHT = (
                0.75 if adaptive else weight
            )

            row, audit = v1.run_extension(
                rec=screen_by[sid],
                universe=universe,
                warm_rounds=warm[sid],
                checkpoint=checkpoint,
                bank_dir=banks,
                device=DEVICE,
                arm=(
                    "AdaptiveHSA"
                    if adaptive
                    else "FixedBlend"
                ),
                original=original
            )

        finally:

            v1.INITIAL_HSA_WEIGHT = old_weight

        row["arm"] = label
        row["publication"] = publication_map[sid]
        row["initial_hsa_weight"] = weight
        row["result_source"] = "new_campaign"

        for entry in audit:

            entry["arm"] = label

            if not adaptive:

                assert np.isclose(
                    entry["hsa_weight"],
                    weight
                )

        if not adaptive:

            assert np.isclose(
                row["final_hsa_weight"],
                weight
            )

        tmp = saved.with_suffix(".tmp")

        tmp.write_text(json.dumps({
            "row": row,
            "audit": audit
        }, indent=2))

        tmp.replace(saved)

    # Verify identical selection budgets and warm starts.

    ref = reference.loc[(sid, "AdaptiveHSA")]

    assert row["picks"] == ref["picks"]

    assert json.loads(
        row["round_cumulative_hits"]
    )[:3] == json.loads(
        ref["round_cumulative_hits"]
    )[:3]

    print(
        f"{sid:20s} {label:15s} "
        f"hits={row['hits']:4d} "
        f"recall={row['recall']:.4f}",
        flush=True
    )

    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    return row


# ============================================================
# 5. REPRODUCIBILITY CHECK: FIXED 75%
# ============================================================

rows = []
reproduction = []

print("\n===== REPLAY FIXED 75% CONTROL =====")

for sid in ids:

    row = run_campaign(
        sid,
        "Fixed_75",
        0.75
    )

    ref = reference.loc[(sid, "FixedBlend")]

    reproduction.append({
        "screen": sid,
        "original_hits": int(ref["hits"]),
        "replayed_hits": row["hits"],
        "hits_match": bool(
            row["hits"] == ref["hits"]
        ),
        "selection_hash_match": bool(
            row["picks_sha"] == ref["picks_sha"]
        )
    })

    rows.append(row)

repro = pd.DataFrame(reproduction)

repro.to_csv(
    out / "fixed75_reproduction.csv",
    index=False
)

exact_matches = int(
    repro["selection_hash_match"].sum()
)

print("\nControl hit-count matches:",
      repro["hits_match"].sum(), "/ 15")

print("Exact selection matches:",
      exact_matches, "/ 15")

# ============================================================
# 6. TEST THREE ADDITIONAL FIXED WEIGHTS
# ============================================================

WEIGHTS = [
    ("Fixed_25", 0.25),
    ("Fixed_50", 0.50),
    ("Fixed_90", 0.90)
]

for label, weight in WEIGHTS:

    print(
        f"\n===== {label}: HSA WEIGHT {weight:.2f} =====",
        flush=True
    )

    for i, sid in enumerate(ids, 1):

        print(f"[{i}/15]", end=" ")

        rows.append(
            run_campaign(sid, label, weight)
        )

# ============================================================
# 7. ADAPTIVE COMPARATOR
# ============================================================

# Reuse the completed Adaptive HSA results if the
# fixed-75 trajectories reproduce exactly.
#
# Otherwise, rerun Adaptive HSA under the current
# numerical environment for a contemporaneous comparison.

if exact_matches == 15:

    print("\nReusing completed Adaptive HSA results.")

    for sid in ids:

        row = reference.loc[
            (sid, "AdaptiveHSA")
        ].to_dict()

        row["screen"] = sid
        row["arm"] = "AdaptiveHSA"
        row["publication"] = publication_map[sid]
        row["initial_hsa_weight"] = 0.75
        row["result_source"] = "frozen_v1_results"

        rows.append(row)

    adaptive_reused = True

else:

    print(
        "\nNumerical reproducibility differs. "
        "Rerunning Adaptive HSA for a fair comparison."
    )

    for sid in ids:

        rows.append(
            run_campaign(
                sid,
                "AdaptiveHSA",
                0.75,
                adaptive=True
            )
        )

    adaptive_reused = False

# ============================================================
# 8. VERIFY MATCHED EXPERIMENT
# ============================================================

df = pd.DataFrame(rows)

assert len(df) == 75

assert not df.duplicated(
    ["screen", "arm"]
).any()

assert df.groupby("arm")["picks"].sum().eq(
    14650
).all()

assert df.groupby("arm")["screen"].nunique().eq(
    15
).all()

assert v1.INITIAL_HSA_WEIGHT == 0.75

df.to_csv(
    out / "fixed_weight_results.csv",
    index=False
)

# ============================================================
# 9. OVERALL COMPARISON
# ============================================================

summary = df.groupby("arm").agg(
    screens=("screen", "nunique"),
    total_hits=("hits", "sum"),
    mean_recall=("recall", "mean"),
    mean_ef=("ef", "mean"),
    measured=("n_measured", "sum"),
    picks=("picks", "sum")
)

publication_recall = (
    df.groupby(
        ["publication", "arm"]
    )["recall"]
    .mean()
    .unstack()
    .mean()
)

summary["publication_weighted_recall"] = (
    publication_recall
)

summary["mean_recall_pct"] = (
    summary["mean_recall"] * 100
)

summary["delta_hits_vs_adaptive"] = (
    summary["total_hits"]
    - summary.loc["AdaptiveHSA", "total_hits"]
)

summary["delta_recall_vs_adaptive_pp"] = (
    summary["mean_recall"]
    - summary.loc["AdaptiveHSA", "mean_recall"]
) * 100

summary = summary.sort_values(
    "mean_recall",
    ascending=False
)

summary.to_csv(
    out / "fixed_weight_summary.csv"
)

print("\n===== FIXED WEIGHT SENSITIVITY SUMMARY =====")
print(summary.round(4).to_string())

# ============================================================
# 10. PAIRED SCREEN COMPARISONS
# ============================================================

hits = df.pivot(
    index="screen",
    columns="arm",
    values="hits"
)

recall = df.pivot(
    index="screen",
    columns="arm",
    values="recall"
)

comparisons = []

for label in [
    "Fixed_25",
    "Fixed_50",
    "Fixed_75",
    "Fixed_90"
]:

    delta = (
        recall["AdaptiveHSA"] - recall[label]
    ) * 100

    comparisons.append({
        "comparator": label,
        "adaptive_additional_hits": int(
            (hits["AdaptiveHSA"] - hits[label]).sum()
        ),
        "adaptive_recall_delta_pp": float(
            delta.mean()
        ),
        "adaptive_wins": int(
            (delta > 1e-12).sum()
        ),
        "ties": int(
            (delta.abs() <= 1e-12).sum()
        ),
        "adaptive_losses": int(
            (delta < -1e-12).sum()
        )
    })

paired = pd.DataFrame(comparisons)

paired.to_csv(
    out / "adaptive_vs_fixed_comparisons.csv",
    index=False
)

hits.to_csv(
    out / "paired_hits.csv"
)

recall.to_csv(
    out / "paired_recall.csv"
)

print("\n===== ADAPTIVE VS EACH FIXED WEIGHT =====")
print(paired.round(4).to_string(index=False))

print("\n===== HISTORICAL DEVELOPMENT REFERENCES =====")

print(
    baseline.groupby("arm").agg(
        total_hits=("hits", "sum"),
        mean_recall=("recall", "mean")
    ).round(4).to_string()
)

# ============================================================
# 11. PROVENANCE
# ============================================================

(out / "provenance.json").write_text(json.dumps({
    "version": version,
    "development_fingerprint": fingerprint,
    "status": "exploratory fixed-weight sensitivity analysis",
    "cohort": "original 15 GPT-OSS development screens",
    "fixed_weights": [0.25, 0.50, 0.75, 0.90],
    "adaptive_parameters_changed": False,
    "adaptive_results_reused": adaptive_reused,
    "fixed75_exact_reproduction_count": exact_matches,
    "device": DEVICE,
    "new_fixed_weight_campaigns": 45,
    "fixed75_control_replays": 15,
    "adaptive_replays": 0 if adaptive_reused else 15,
    "api_calls_required": 0,
    "asset_hashes": asset_hashes,
    "limitations": [
        "Previously examined development screens.",
        "Fixed weights assessed on the same development cohort.",
        "Descriptive sensitivity analysis, not independent confirmation.",
        "A best-performing fixed weight would require separate validation."
    ]
}, indent=2))

print("\nFIXED WEIGHT SENSITIVITY COMPLETE")
print("Adaptive parameters changed: False")
print("Additional API calls: 0")
print("Results saved to:", out)
