#ST
"""
scGPT pretrained checkpoint and device choice, shared by run_scgpt.py. Runs with .venv-scgpt.

Checkpoint: the official "whole-human" model (pretrained on 33M normal human cells), from the Google Drive
folder linked in the scGPT README. Kept in data/scgpt/whole_human/ (gitignored, bind-mounted in Docker):
  best_model.pt, args.json, vocab.json
Download once (asks y/N first):
  .venv-scgpt/bin/python src/06_perturbation/scgpt_model.py
Device check (what run_scgpt.py would use):
  .venv-scgpt/bin/python src/06_perturbation/scgpt_model.py --check-device

Device rule: CPU by default. The GPU is tried only when asked (--device auto/cuda or SCGPT_DEVICE=auto/cuda,
which docker-compose.gpu.yml sets), and any CUDA problem falls back to CPU with a warning instead of stopping.
"""

# IMPORTS
import argparse
import os
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MODEL_DIR = ROOT / "data" / "scgpt" / "whole_human"
MODEL_FILES = ("best_model.pt", "args.json", "vocab.json")
FOLDER_URL = "https://drive.google.com/drive/folders/1oWh_-ZRdhtoGQ2Fw24HP41FgLoomVo-y"
DOWNLOAD_NOTE = f"scGPT whole-human checkpoint (~200 MB) from {FOLDER_URL} into {MODEL_DIR.relative_to(ROOT)}"
DEVICE_ENV = "SCGPT_DEVICE"
DEVICE_CHOICES = ("cpu", "auto", "cuda")


def model_ready(model_dir=MODEL_DIR):
    return all((Path(model_dir) / f).is_file() for f in MODEL_FILES)


def download_model(model_dir=MODEL_DIR):
    """Downloads into a temp folder first, so a failed download leaves no half checkpoint."""
    import gdown

    model_dir = Path(model_dir)
    model_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=model_dir.parent) as tmp:
        gdown.download_folder(FOLDER_URL, output=tmp, quiet=False)
        found = {p.name: p for p in Path(tmp).rglob("*") if p.name in MODEL_FILES}
        missing = [f for f in MODEL_FILES if f not in found]
        if missing:
            raise RuntimeError(f"Download incomplete, missing {missing}; nothing was saved")
        model_dir.mkdir(exist_ok=True)
        for name, path in found.items():
            shutil.move(str(path), model_dir / name)
    return model_dir


def pick_device(requested=None):
    """Returns (torch.device, note). requested: cpu / auto / cuda; None reads SCGPT_DEVICE (default cpu).
    Never raises for GPU problems: a missing GPU, a driver mismatch or a torch build without kernels for
    this GPU all end on CPU, so the run always finishes."""
    import torch

    requested = (requested or os.environ.get(DEVICE_ENV) or "cpu").strip().lower()
    if requested not in DEVICE_CHOICES:
        warnings.warn(f"Unknown device '{requested}', using CPU")
        requested = "cpu"
    if requested == "cpu":
        return torch.device("cpu"), "cpu (default)"
    try:
        if not torch.cuda.is_available():
            raise RuntimeError("torch.cuda.is_available() is False")
        # A real kernel launch: is_available() can be True while this GPU has no kernels in the torch build
        x = torch.ones(64, 64, device="cuda")
        float((x @ x).sum())
        name = torch.cuda.get_device_name(0)
        return torch.device("cuda"), f"cuda ({name})"
    except Exception as e:  # any CUDA failure -> CPU, by design
        warnings.warn(f"GPU requested ({requested}) but not usable, using CPU: {e}")
        return torch.device("cpu"), f"cpu (GPU not usable: {e})"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check-device", action="store_true", help="print the device run_scgpt.py would use")
    parser.add_argument("--device", choices=DEVICE_CHOICES, default=None,
                        help=f"with --check-device; default: ${DEVICE_ENV} or cpu")
    parser.add_argument("--yes", action="store_true", help="download without asking")
    args = parser.parse_args()

    if args.check_device:
        device, note = pick_device(args.device)
        print(f"device: {device} | {note}")
        return 0
    if model_ready():
        print(f"Model already present: {MODEL_DIR}")
        return 0
    if not args.yes and input(f"Download {DOWNLOAD_NOTE}?\n[y/N] ").strip().lower() != "y":
        print("Not downloaded.")
        return 1
    print(f"Saved to {download_model()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
