#ST
# One Linux image with all three Python environments, so the pipeline runs the same on Windows, macOS and Linux.
#   /app/.venv              Python 3.14  main env: agent, scanpy, Palantir      (requirements.txt)
#   /app/.venv-scenic       Python 3.10  pySCENIC only, grn stage               (requirements-scenic.txt)
#   /app/.venv-celloracle   Python 3.10  CellOracle only, perturbation stage    (scripts/install_celloracle_env.sh)
#   /app/.venv-scgpt        Python 3.11  scGPT only, perturbation               (scripts/install_scgpt_env.sh)
# The envs sit at the same project-relative paths the code already uses, so no code path changes in the container.
# Code and data are bind-mounted by docker-compose.yml; the image holds only the environments.
# Build: docker compose build

# Set by Docker to the CPU architecture being built (amd64 = Intel/AMD, arm64 = ARM); used to pick an arm64-only setting below
ARG TARGETARCH

FROM debian:bookworm-slim AS base

# gcc/OpenMP: velocyto is compiled from source; curl: its sdist download; git: agent may inspect history
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential curl ca-certificates git \
    && rm -rf /var/lib/apt/lists/*

# Pinned uv, so the same resolver and managed Python builds are used on every build
COPY --from=ghcr.io/astral-sh/uv:0.9.5 /uv /uvx /usr/local/bin/
ENV UV_PYTHON_INSTALL_DIR=/opt/uv-python \
    UV_LINK_MODE=copy \
    UV_NO_CACHE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /app

# Main env
COPY requirements.txt ./
RUN uv venv .venv --python 3.14 \
    && uv pip install --python .venv/bin/python -r requirements.txt

# SCENIC env
COPY requirements-scenic.txt ./
RUN uv venv .venv-scenic --python 3.10 \
    && uv pip install --python .venv-scenic/bin/python -r requirements-scenic.txt

# CellOracle env (order-sensitive build, see the script)
# Some CellOracle deps have no arm64 (aarch64) wheel and compile from source:
#   zlib1g-dev: pyBigWig (celloracle -> gimmemotifs -> biofluff) needs zlib.h
#   cmake:      louvain builds its vendored igraph C core with CMake
RUN apt-get update && apt-get install -y --no-install-recommends zlib1g-dev cmake \
    && rm -rf /var/lib/apt/lists/*

# arm64 only: numba's LLVM crashes ("incomplete machine model") tuning for newer arm64 CPUs it only partly knows,
# e.g. Snapdragon X (Oryon); compiling for a generic arm64 CPU avoids it. On amd64 numba keeps tuning for the
# host CPU (AVX etc.), so nothing changes there. Docker builds only the stage that FROM numba-${TARGETARCH} picks.
FROM base AS numba-amd64
FROM base AS numba-arm64
ENV NUMBA_CPU_NAME=generic
FROM numba-${TARGETARCH}

COPY requirements-celloracle-build.txt requirements-celloracle.txt ./
COPY scripts/install_celloracle_env.sh scripts/
# Strip CR first: a Windows checkout without .gitattributes gives the script CRLF endings, which bash rejects
RUN sed -i 's/\r$//' scripts/install_celloracle_env.sh && bash scripts/install_celloracle_env.sh

# scGPT env (torch build chosen by CPU architecture, see the script)
# gfortran: scikit-misc (requirements-scgpt.txt) has no arm64 wheel; its source build compiles Fortran code
RUN apt-get update && apt-get install -y --no-install-recommends gfortran \
    && rm -rf /var/lib/apt/lists/*
COPY requirements-scgpt.txt ./
COPY scripts/install_scgpt_env.sh scripts/
RUN sed -i 's/\r$//' scripts/install_scgpt_env.sh && bash scripts/install_scgpt_env.sh

# Test runner (tests/), main env only. Kept out of requirements.txt so adding it does not rebuild every env.
RUN uv pip install --python .venv/bin/python pytest==9.2.0

# The main env first on PATH: `python` in the container and in the agent's commands means .venv
ENV PATH=/app/.venv/bin:$PATH

ENTRYPOINT ["python", "src/agent/run.py"]
CMD ["--help"]
