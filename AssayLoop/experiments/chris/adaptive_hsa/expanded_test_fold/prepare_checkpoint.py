
# ============================================================
# PREPARE FROZEN ASSAYFORMER AND HSA ASSETS
# ============================================================

REPRO = AL / "_reproduction"
REPRO.mkdir(exist_ok=True)

BUNDLE = REPRO / "bundle"

ARCHIVE = (
    REPRO /
    "assayloop-presentation-reproduction-2026-10-22.tar.gz"
)

URL = (
    "https://github.com/jhouser220/capstone/releases/download/"
    "odysseus-assayloop-reproduction-2026-10-22/"
    "assayloop-presentation-reproduction-2026-10-22.tar.gz"
)

EXPECTED_SHA = (
    "19d409b2ab048ff1b8f402183d33bd0073efb0995a5ffa8049b6e08dc0e93903"
)


def sha256_file(path):
    h = hashlib.sha256()

    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)

    return h.hexdigest()


if not ARCHIVE.exists():

    print("Downloading reproduction bundle...")

    tmp = ARCHIVE.with_suffix(".part")

    urllib.request.urlretrieve(URL, tmp)

    assert sha256_file(tmp) == EXPECTED_SHA

    tmp.replace(ARCHIVE)


assert sha256_file(ARCHIVE) == EXPECTED_SHA, (
    "Reproduction bundle checksum mismatch"
)

CHECKPOINT = BUNDLE / "checkpoint"

if (
    not (CHECKPOINT / "model_last.pt").exists()
    or not (BUNDLE / "banks/1566.npz").exists()
):

    print("Extracting reproduction bundle...")

    with tarfile.open(ARCHIVE, "r:gz") as tf:
        tf.extractall(REPRO, filter="data")


assert (CHECKPOINT / "model_last.pt").exists()
assert (BUNDLE / "banks/1566.npz").exists()


print("Frozen reproduction bundle and checkpoint ready.")
