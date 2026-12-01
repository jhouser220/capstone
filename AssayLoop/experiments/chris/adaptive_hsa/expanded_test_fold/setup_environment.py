
# ============================================================
# ADAPTIVE HSA — Christopher Rizo
# MIDS Capstone
#
# Compare:
#   1. AssayFormer
#   2. HSA
#   3. Fixed Blend
#   4. Adaptive HSA
#
# Reuse saved GPT-OSS warm starts.
# No new LLM calls or API keys.
# ============================================================

import os
import sys
import subprocess
import shutil
import json
import hashlib
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path("/content")
WORK = ROOT / "adaptive_hsa"
WORK.mkdir(parents=True, exist_ok=True)

# Start with one screen to verify implementation.
# Set to None to run all 15 screens.
MAX_SCREENS = 1

# Optional persistent storage between Colab sessions.
SAVE_TO_DRIVE = False

REPO_URL = "https://github.com/jhouser220/capstone.git"

PINS = {
    "Jeff": "3b83fb26e43fa2e42f6d45b383b97ebb82758bf1",
    "Odysseus": "2259d8c846d57a533a0f92ed25cf41917eec71e9",
    "chris-gptoss-handoff": "d16b351aa2d7d7b854b54f90e3dc3977e217339f",
}


def run(command, cwd=None, env=None):
    command = [str(x) for x in command]

    print("+", " ".join(command[:8]), flush=True)

    subprocess.run(
        command,
        cwd=str(cwd) if cwd else None,
        env=env,
        check=True
    )


def git_sha(repo):
    return subprocess.check_output(
        ["git", "rev-parse", "HEAD"],
        cwd=repo,
        text=True
    ).strip()


def checkout_repo(branch, preferred_path):

    pin = PINS[branch]

    # Reuse existing Colab repository if its revision matches.
    if (preferred_path / ".git").exists():
        if git_sha(preferred_path) == pin:
            print("Reusing:", preferred_path)
            return preferred_path

    # Otherwise create a separate checkout.
    # Do not overwrite existing work.
    dest = WORK / ("repo-" + branch.lower())

    if not (dest / ".git").exists():
        run([
            "git", "clone",
            "--branch", branch,
            "--single-branch",
            REPO_URL,
            dest
        ])

    run(["git", "checkout", "--detach", pin], cwd=dest)

    assert git_sha(dest) == pin

    return dest


JEFF = checkout_repo(
    "Jeff",
    ROOT / "capstone-jeff"
)

ODY = checkout_repo(
    "Odysseus",
    ROOT / "capstone-odysseus"
)

CHRIS = checkout_repo(
    "chris-gptoss-handoff",
    ROOT / "capstone-chris-handoff"
)

AL = JEFF / "AssayLoop"

CHRIS_EXP = (
    CHRIS / "AssayLoop/experiments/chris/gptoss_handoff"
)

ORIGINAL_RUNNER = CHRIS_EXP / "run_matched_methods.py"
WARM = CHRIS_EXP / "warm_start_rounds_15_of_15.json"
REFERENCE = CHRIS_EXP / "gptoss_15screen_handoff_results.csv"

assert ORIGINAL_RUNNER.exists()
assert WARM.exists()
assert REFERENCE.exists()

warm_starts = json.loads(WARM.read_text())

assert len(warm_starts) == 15
assert all(len(x) == 3 for x in warm_starts.values())

print("\nSaved GPT-OSS screens:", len(warm_starts))

# ------------------------------------------------------------
# Install AssayLoop environment
# ------------------------------------------------------------

os.environ["PATH"] = (
    str(Path.home() / ".local/bin")
    + ":"
    + os.environ.get("PATH", "")
)

if not shutil.which("uv"):
    run([
        "bash", "-lc",
        "curl -LsSf https://astral.sh/uv/install.sh | sh"
    ])

PY = AL / ".venv/bin/python"

if not PY.exists():

    run(["uv", "python", "install", "3.11"])

    run([
        "uv", "sync",
        "--extra", "torch",
        "--python", "3.11"
    ], cwd=AL)

assert PY.exists()

# Use Jeff's environment, not Odysseus's conflicting
# requirements-reproduction.txt.

ENV = {
    **os.environ,
    "PYTHONPATH": f"{ODY}:{AL / 'src'}",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1"
}

# Explicitly remove LLM provider credentials.
# This experiment should make no provider calls.
for key in [
    "OPENAI_API_KEY",
    "GROQ_API_KEY",
    "ANTHROPIC_API_KEY",
    "AWS_BEARER_TOKEN_BEDROCK",
    "GEMINI_API_KEY"
]:
    ENV.pop(key, None)

run([
    PY, "-c",
    'import torch, numpy, scipy, pandas, assaybench, assayloop; '
    'from experiments.odysseus.assayloop_comparison.adapter import Recipient; '
    'print("Dependencies OK"); '
    'print("Torch:", torch.__version__); '
    'print("CUDA:", torch.cuda.is_available())'
], cwd=AL, env=ENV)

# ------------------------------------------------------------
# Optional Google Drive output
# ------------------------------------------------------------

if SAVE_TO_DRIVE:

    from google.colab import drive
    drive.mount("/content/drive")

    OUTPUT_ROOT = Path(
        "/content/drive/MyDrive/adaptive_hsa_results"
    )

else:

    OUTPUT_ROOT = WORK / "results"

OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)

print("\nEnvironment ready.")
print("Results directory:", OUTPUT_ROOT)
