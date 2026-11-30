
import argparse
import json
import hashlib
import pickle
from pathlib import Path

import numpy as np

from assayloop.amortized.text_embed import (
    EMBED_MODEL,
    EmbeddingCache,
    OpenAITextEmbedder,
    embed_texts,
    screen_description_text,
    _text_key,
)

parser = argparse.ArgumentParser()
parser.add_argument("--external", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)

args = parser.parse_args()

args.out.mkdir(parents=True, exist_ok=True)

with open(
    args.external / "external10_public_rebuild.pkl",
    "rb"
) as f:
    screens = pickle.load(f)

assert len(screens) == 10
assert EMBED_MODEL == "text-embedding-3-small"

cache = EmbeddingCache()

texts = [
    screen_description_text(rec)
    for rec in screens
]

keys = [
    _text_key(text, model=EMBED_MODEL)
    for text in texts
]

missing = len({
    key for key in keys
    if cache.get(key) is None
})

print("External screens:", len(screens))
print("Embedding model:", EMBED_MODEL)
print("Unique missing embeddings:", missing)
print("Cache path:", cache.path)

embedder = OpenAITextEmbedder(
    model=EMBED_MODEL
)

vectors = embed_texts(
    texts,
    embedder,
    cache=cache,
    save=True
)

assert vectors.shape == (10, 1536)
assert np.isfinite(vectors).all()

# Verify persisted embeddings.

persisted = EmbeddingCache()

provenance = []

for rec, key, text, vec in zip(
    screens, keys, texts, vectors
):

    restored = persisted.get(key)

    assert restored is not None
    assert np.array_equal(restored, vec)
    assert np.linalg.norm(vec) > 0

    provenance.append({
        "screen": rec.dataset_name,
        "model": EMBED_MODEL,
        "dimensions": len(vec),
        "description": text,
        "cache_key": key,
        "embedding_sha256": hashlib.sha256(
            vec.tobytes()
        ).hexdigest()
    })

    print(
        f"VERIFIED {rec.dataset_name:40s}"
        f" dimensions={len(vec)}"
    )

# Save reproducible standalone embeddings.

np.savez_compressed(
    args.out / "external_description_embeddings.npz",
    **{
        rec.dataset_name: vec
        for rec, vec in zip(screens, vectors)
    }
)

(args.out / "embedding_provenance.json").write_text(
    json.dumps(provenance, indent=2)
)

print("\n===== EMBEDDING SUMMARY =====")
print("Verified embeddings:", len(provenance))
print("Model:", EMBED_MODEL)
print("Dimensions:", vectors.shape[1])
print("Datasets rebuilt: 0")
print("LLM generation calls: 0")
print("Embedding cache ready.")
