#ST
"""
Quick checks that the four Python environments, the tools and the pipeline's own code work. No agent stage runs.
Run in the Docker image (pytest is installed in .venv only; code for the other envs runs in a subprocess
with that env's python):
  docker compose run --rm --entrypoint python agent -m pytest tests
  docker compose run --rm --entrypoint python agent -m pytest tests -m "env or unit"     # ~1 min
Markers (pick with -m):
  env      each environment imports its tools; scGPT picks CPU unless asked for the GPU
  unit     pure functions on tiny made-up tables, no data
  tools    each tool runs end to end on a small made-up dataset, no downloads
  data     the downloaded data, SCENIC resources and scGPT model; skipped when missing
  network  DGIdb and the Claude API key; skipped when offline or no key
"""

import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ENVS = {"main": ".venv", "scenic": ".venv-scenic", "celloracle": ".venv-celloracle", "scgpt": ".venv-scgpt"}
MARKERS = {
    "env": "each Python environment imports its tools",
    "unit": "pure functions on tiny made-up tables, no data",
    "tools": "each tool runs end to end on a small made-up dataset, no downloads",
    "data": "downloaded data, SCENIC resources, scGPT model; skipped when missing",
    "network": "DGIdb and the Claude API; skipped when offline or no key",
}


def pytest_configure(config):
    for name, text in MARKERS.items():
        config.addinivalue_line("markers", f"{name}: {text}")


def env_python(env):
    """The env's python (Linux/Docker or Windows layout), or None when the env is not built here."""
    base = ROOT / ENVS[env]
    for path in (base / "bin" / "python", base / "Scripts" / "python.exe"):
        if path.is_file():
            return path
    return None


@pytest.fixture
def run_in(tmp_path):
    """run_in(env, code, args) runs code (a string, or a Path to a project script) with that env's python from
    the project root and returns stdout. Strings go to a script file, not -c, so dask/multiprocessing workers
    can re-import it. Skips when the env is missing; fails with the env's own output otherwise."""
    count = [0]

    def _run(env, code, args=(), timeout=900, set_env=None, drop_env=()):
        py = env_python(env)
        if py is None:
            pytest.skip(f"{ENVS[env]} not found here (all four envs are built in the Docker image)")
        if isinstance(code, Path):
            script = code
        else:
            count[0] += 1
            script = tmp_path / f"_run_{env}_{count[0]}.py"
            script.write_text(textwrap.dedent(code), encoding="utf-8")
        child_env = {k: v for k, v in os.environ.items() if k not in drop_env}
        child_env.update(set_env or {})
        proc = subprocess.run([str(py), str(script), *map(str, args)], cwd=ROOT, capture_output=True,
                              text=True, timeout=timeout, env=child_env)
        assert proc.returncode == 0, f"[{env}] exit {proc.returncode}\n{proc.stdout[-3000:]}\n{proc.stderr[-4000:]}"
        return proc.stdout
    return _run


def import_src(folder):
    """Makes src/<folder> importable in the test process (main env)."""
    path = str(ROOT / "src" / folder)
    if path not in sys.path:
        sys.path.insert(0, path)


def need(path, what):
    """Skips the test with a clear reason when a downloaded file or folder is missing."""
    path = ROOT / path
    if not path.exists() or (path.is_dir() and not any(path.iterdir())):
        pytest.skip(f"{what} missing: {path.relative_to(ROOT).as_posix()}")
    return path
