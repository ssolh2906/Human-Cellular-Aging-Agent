#!/usr/bin/env bash
# Build .venv-scgpt (Python 3.11) for the scGPT perturbation step. Linux only (the Docker image). From the project root:
#   bash scripts/install_scgpt_env.sh
# torch: on x86_64 the CUDA 12.8 build (needed for RTX 50xx; it runs on CPU-only machines too), elsewhere
# (arm64, e.g. Docker on Apple Silicon) the CPU build. Whether the GPU is used is decided at run time, not here.
set -euo pipefail

VENV=.venv-scgpt
PY="$VENV/bin/python"
TORCH_VERSION=2.8.0
# Pinned scGPT commit: 0.2.5 on GitHub, the first version without the torchtext dependency (not on PyPI)
SCGPT_COMMIT=cebd6fae655b9c585a4807daa3ac31bb764f06b4

[ -x "$PY" ] || uv venv "$VENV" --python 3.11

if [ "$(uname -m)" = "x86_64" ]; then
    TORCH_INDEX=https://download.pytorch.org/whl/cu128
else
    TORCH_INDEX=https://download.pytorch.org/whl/cpu
fi
uv pip install --python "$PY" --index-url "$TORCH_INDEX" "torch==$TORCH_VERSION"
uv pip install --python "$PY" -r requirements-scgpt.txt
uv pip install --python "$PY" --no-deps "scgpt @ git+https://github.com/bowang-lab/scGPT.git@$SCGPT_COMMIT"

# Import check only; no GPU is visible during docker build, so CUDA is not tested here
"$PY" -c "import torch, scgpt; print('scgpt ok | torch', torch.__version__, '| built for CUDA', torch.version.cuda)"
