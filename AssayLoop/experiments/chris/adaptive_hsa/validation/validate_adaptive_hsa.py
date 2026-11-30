
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from assaybench.data.screens import gene_universe
from assaybench.data.screen_sets import manifest_path
from assayloop.tasks.screen_sets import load_screens


parser = argparse.ArgumentParser()

parser.add_argument("--v1", required=True, type=Path)
parser.add_argument("--runner", required=True, type=Path)
parser.add_argument("--warm", required=True, type=Path)
parser.add_argument("--bundle", required=True, type=Path)
parser.add_argument("--checkpoint", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)

args = parser.parse_args()

# ------------------------------------------------------------
# Verify v1 is unchanged
# ------------------------------------------------------------

fingerprint = hashlib.sha256(
    args.v1.read_bytes()
    + args.runner.read_bytes()
    + args.warm.read_bytes()
).hexdigest()[:12]

assert fingerprint == "aef47288107b", (
    "V1 differs from the completed development experiment."
)

spec = importlib.util.spec_from_file_location(
    "adaptive_hsa_v1", args.v1
)

v1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1)

original = v1.load_original_runner(args.runner)

# ------------------------------------------------------------
# Load separate validation screens
# ------------------------------------------------------------

development_warm = json.loads(
    args.warm.read_text()
)

test_manifest = yaml.safe_load(
    Path(manifest_path("assayloop-test")).read_text()
)

validation_manifest = yaml.safe_load(
    Path(manifest_path("assayloop-validation")).read_text()
)

development_publications = {
    str(s["source_id"])
    for s in test_manifest["screens"]
    if str(s["dataset_name"]) in development_warm
}

validation_metadata = {
    str(s["dataset_name"]): s
    for s in validation_manifest["screens"]
}

validation_screens = load_screens(
    target_set="paper_validation"
)

# Preserve the candidate universe used in v1,
# rather than derive it from validation-screen membership.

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

# ------------------------------------------------------------
# Prepare historical banks without target-publication leakage
# ------------------------------------------------------------

template = args.bundle / "banks/1566.npz"

with np.load(template, allow_pickle=False) as b:

    genes = b["genes"].astype(str)
    residual = b["residual"].copy()
    availability = b["availability"].copy()
    scalar_c = float(b["scalar_c"])
    donors = b["donor_publications"].astype(str)

assert len(donors) == 134

assert set(universe).issubset(set(genes))

donor_publications = set(donors.tolist())

version = hashlib.sha256(
    Path(__file__).read_bytes()
    + args.v1.read_bytes()
    + args.runner.read_bytes()
    + args.warm.read_bytes()
).hexdigest()[:12]

out = args.out / version
out.mkdir(parents=True, exist_ok=True)

banks = out / "banks"
banks.mkdir(exist_ok=True)

completed = out / "completed_arms"
completed.mkdir(exist_ok=True)

eligible = []
excluded = []

for rec in validation_screens:

    sid = rec.dataset_name

    metadata = validation_metadata[sid]
    publication = str(metadata["source_id"])

    if sid in development_warm:

        excluded.append({
            "screen": sid,
            "reason": "Development screen"
        })

        continue

    if publication in development_publications:

        excluded.append({
            "screen": sid,
            "reason": "Development publication overlap"
        })

        continue

    if publication in donor_publications:

        excluded.append({
            "screen": sid,
            "reason": "Historical donor publication overlap"
        })

        continue

    # Check cached description embedding.
    # Refuse remote embedding calls.

    try:

        original.cached_description(rec)

    except RuntimeError as error:

        if "embedding missing" not in str(error).lower():
            raise

        excluded.append({
            "screen": sid,
            "reason": str(error)
        })

        continue

    np.savez_compressed(
        banks / f"{sid}.npz",
        genes=genes,
        residual=residual,
        availability=availability,
        mean=np.zeros(32, dtype=np.float64),
        scalar_c=np.float64(scalar_c),
        query_publication=np.array(publication),
        donor_publications=donors
    )

    eligible.append(rec)

pd.DataFrame(
    excluded,
    columns=["screen", "reason"]
).to_csv(
    out / "excluded_screens.csv",
    index=False
)

print("\nValidation cohort:", len(validation_screens))
print("Eligible screens:", len(eligible))
print("Excluded screens:", excluded)
print("Candidate universe:", len(universe))

assert eligible, "No eligible validation screens."

# ------------------------------------------------------------
# Matched random warm starts
# No target labels or target library membership are used
# to select these genes.
# ------------------------------------------------------------

warm = {}

for rec in eligible:

    sid = rec.dataset_name

    seed = int(
        hashlib.sha256(
            f"validation-v1|{sid}|0".encode()
        ).hexdigest()[:8],
        16
    )

    rng = np.random.default_rng(seed)

    selected = rng.choice(
        universe,
        size=300,
        replace=False
    ).tolist()

    warm[sid] = [
        selected[0:100],
        selected[100:200],
        selected[200:300]
    ]

(out / "validation_warm_starts.json").write_text(
    json.dumps(warm, indent=2)
)

# ------------------------------------------------------------
# Compare all four frozen methods
# ------------------------------------------------------------

arms = [
    "AssayFormer",
    "HSA",
    "FixedBlend",
    "AdaptiveHSA"
]

rows = []
audits = []

for i, rec in enumerate(eligible, 1):

    sid = rec.dataset_name

    print(
        f"\n===== SCREEN {i}/{len(eligible)}: {sid} =====",
        flush=True
    )

    for arm in arms:

        saved = completed / f"{sid}_{arm}.json"

        if saved.exists():

            data = json.loads(saved.read_text())

            row = data["row"]
            audit = data["audit"]

            print("Reusing:", arm)

        else:

            if arm in ("AssayFormer", "HSA"):

                row = original.run_arm(
                    rec=rec,
                    universe=universe,
                    rounds=warm[sid],
                    checkpoint=args.checkpoint,
                    bank_dir=banks,
                    arm=arm,
                    device="cpu",
                    protocol="handoff",
                    atlas=None
                )

                audit = []

            else:

                row, audit = v1.run_extension(
                    rec=rec,
                    universe=universe,
                    warm_rounds=warm[sid],
                    checkpoint=args.checkpoint,
                    bank_dir=banks,
                    device="cpu",
                    arm=arm,
                    original=original
                )

            assert row["picks"] == 1000

            row["publication"] = str(
                validation_metadata[sid]["source_id"]
            )

            row["cohort"] = "paper_validation"
            row["warm_start"] = "matched_random_300"

            tmp = saved.with_suffix(".tmp")

            tmp.write_text(json.dumps({
                "row": row,
                "audit": audit
            }, indent=2))

            tmp.replace(saved)

        rows.append(row)
        audits.extend(audit)

        print(
            f"{arm:15s} "
            f"hits={row['hits']:4d} | "
            f"recall={row['recall']:.4f} | "
            f"measured={row['n_measured']}",
            flush=True
        )

        pd.DataFrame(rows).to_csv(
            out / "validation_results.csv",
            index=False
        )

        pd.DataFrame(audits).to_csv(
            out / "validation_weight_history.csv",
            index=False
        )

# ------------------------------------------------------------
# Analyze validation results
# ------------------------------------------------------------

df = pd.DataFrame(rows)

assert len(df) == len(eligible) * 4

assert df.groupby("arm")["picks"].sum().eq(
    len(eligible) * 1000
).all()

for sid, group in df.groupby("screen"):

    curves = [
        json.loads(x)[:3]
        for x in group["round_cumulative_hits"]
    ]

    assert all(c == curves[0] for c in curves)

summary = df.groupby("arm").agg(
    screens=("screen", "nunique"),
    total_hits=("hits", "sum"),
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

# Publication-level recall avoids giving publications
# with many related screens disproportionate influence.

publication_recall = (
    df.groupby(["publication", "arm"])["recall"]
    .mean()
    .unstack()
)

summary["publication_weighted_recall"] = (
    publication_recall.mean()
)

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

print("\n===== VALIDATION SUMMARY =====")
print(summary.round(4).to_string())

print("\n===== SCREEN-LEVEL HITS =====")
print(hits.to_string())

print("\n===== ADAPTIVE HSA COMPARISONS =====")

for arm in ["AssayFormer", "HSA", "FixedBlend"]:

    delta = hits["AdaptiveHSA"] - hits[arm]

    print(
        f"Adaptive vs {arm}: "
        f"{int((delta > 0).sum())} wins, "
        f"{int((delta == 0).sum())} ties, "
        f"{int((delta < 0).sum())} losses; "
        f"{delta.sum():+d} hits"
    )

summary.to_csv(out / "validation_summary.csv")
hits.to_csv(out / "paired_hits.csv")
recall.to_csv(out / "paired_recall.csv")

publication_recall.to_csv(
    out / "publication_recall.csv"
)

(out / "provenance.json").write_text(
    json.dumps({
        "method": "Frozen Adaptive HSA v1",
        "development_fingerprint": fingerprint,
        "cohort": "paper_validation",
        "warm_start": "Three matched random batches",
        "candidate_universe": len(universe),
        "eligible_screens": [
            r.dataset_name for r in eligible
        ],
        "excluded": excluded,
        "device": "cpu",
        "hyperparameter_changes": False
    }, indent=2)
)

print("\nValidation complete.")
print("Results saved to:", out)
