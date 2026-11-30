
import argparse
import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from assaybench.data.screens import gene_universe
from assaybench.data.screen_sets import manifest_path
from assayloop.tasks.screen_sets import load_screens

from assayloop.amortized.text_embed import (
    EMBED_MODEL,
    EmbeddingCache,
    _text_key,
    screen_description_text,
)

parser = argparse.ArgumentParser()

parser.add_argument("--external", type=Path, required=True)
parser.add_argument("--bundle", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)

args = parser.parse_args()

args.out.mkdir(parents=True, exist_ok=True)

# Load previously reconstructed screens.

with open(
    args.external / "external10_public_rebuild.pkl",
    "rb"
) as f:
    screens = pickle.load(f)

verification = json.loads(
    (args.external / "external10_verification.json").read_text()
)

metadata = {
    r["screen"]: r for r in verification
}

PUBLICATIONS = {
    "E225": "41860961",
    "E226": "38467609",
    "E232": "39715471",
    "E236": "40098013",
    "E239": "42557320",
    "E245": "41610849",
}

assert len(screens) == 10

# Reuse the existing historical bank template.

template = args.bundle / "banks" / "1566.npz"

assert template.exists(), "Historical bank template missing."

with np.load(template, allow_pickle=False) as b:

    donors = set(
        b["donor_publications"].astype(str).tolist()
    )

    bank_genes = set(
        b["genes"].astype(str).tolist()
    )

assert len(donors) == 134

# Preserve the exact candidate universe used previously.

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

assert set(universe).issubset(bank_genes)

# Check publication overlap.

benchmark_publications = set()

for split in ["assayloop-test", "assayloop-validation"]:

    manifest = yaml.safe_load(
        Path(manifest_path(split)).read_text()
    )

    benchmark_publications.update(
        str(s["source_id"])
        for s in manifest["screens"]
    )

# Check existing description embeddings.
# Cache lookup only: no external API calls.

cache = EmbeddingCache()

rows = []
descriptions = {}

for rec in screens:

    sid = rec.dataset_name
    meta = metadata[sid]

    team_id = meta["team_id"]

    publication = PUBLICATIONS[
        team_id.split("_")[0]
    ]

    description = screen_description_text(rec)

    key = _text_key(
        description,
        model=EMBED_MODEL
    )

    embedding = cache.get(key)

    embedding_ok = (
        embedding is not None
        and np.asarray(embedding).shape == (1536,)
        and np.isfinite(embedding).all()
        and np.linalg.norm(embedding) > 0
    )

    donor_overlap = publication in donors

    benchmark_overlap = (
        publication in benchmark_publications
    )

    counts_verified = (
        rec.num_genes == meta["genes"]
        and rec.total_hits == meta["hits"]
    )

    descriptions[sid] = {
        "publication": publication,
        "team_id": team_id,
        "description": description,
        "cache_key": key,
        "embedding_cached": bool(embedding_ok)
    }

    rows.append({
        "screen": sid,
        "publication": publication,
        "genes": rec.num_genes,
        "hits": rec.total_hits,
        "gene_delta": meta["gene_delta"],
        "hit_delta": (
            rec.total_hits - meta["expected_hits"]
        ),
        "counts_verified": counts_verified,
        "donor_overlap": donor_overlap,
        "benchmark_overlap": benchmark_overlap,
        "embedding_cached": bool(embedding_ok),
        "ready": bool(
            embedding_ok
            and counts_verified
            and not donor_overlap
            and not benchmark_overlap
        )
    })

df = pd.DataFrame(rows)

df.to_csv(
    args.out / "external_preflight.csv",
    index=False
)

(args.out / "external_descriptions.json").write_text(
    json.dumps(descriptions, indent=2)
)

print("\n===== EXTERNAL PREFLIGHT =====\n")

print(df.to_string(index=False))

print("\n===== SUMMARY =====")

print("External screens:", len(df))
print("External publications:", df.publication.nunique())
print("Historical donor publications:", len(donors))
print("Candidate universe:", len(universe))
print("Verified reconstructed counts:", df.counts_verified.sum())
print("Historical donor overlaps:", df.donor_overlap.sum())
print("Benchmark publication overlaps:", df.benchmark_overlap.sum())
print("Cached embeddings:", df.embedding_cached.sum())
print("Ready-to-run screens:", df.ready.sum())

print("\nNo datasets rebuilt.")
print("No embedding API calls.")
print("No experiments launched.")
