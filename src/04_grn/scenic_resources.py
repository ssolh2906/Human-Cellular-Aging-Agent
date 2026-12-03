#ST
"""
SCENIC resource files for the grn stage (TF list, motif annotation, cisTarget ranking databases, ~720 MB).

run.py calls ensure() before the grn stage starts: if a file is missing it asks y/N on the terminal and downloads it
to data/scenic/, so the agent never downloads anything itself. Can also be run on its own:
  python src/04_grn/scenic_resources.py
"""

# IMPORTS
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCENIC_DIR = ROOT / "data" / "scenic"
# seconds to wait for the server to send the next piece of data (not a limit on the whole download)
DOWNLOAD_TIMEOUT = 300
DOWNLOAD_RETRIES = 6   # tries per file; each retry continues where the last one stopped

_BASE = "https://resources.aertslab.org/cistarget"
_DB = f"{_BASE}/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based"
# (file name, url) - hg38, motif collection v10; both gene-based databases, as in the SCENIC protocol
RESOURCES = [
    ("allTFs_hg38.txt", f"{_BASE}/tf_lists/allTFs_hg38.txt"),
    ("motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl", f"{_BASE}/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"),
    ("hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
     f"{_DB}/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"),
    ("hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
     f"{_DB}/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"),
]


SCENIC_PY = ROOT / ".venv-scenic" / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
_ENV_HELP = ("Create it from the project root:\n"
             "  uv venv .venv-scenic --python 3.10\n"
             f"  uv pip install --python {SCENIC_PY.relative_to(ROOT).as_posix()} -r requirements-scenic.txt")


def env_ready():
    """pySCENIC only runs in its own env (requirements-scenic.txt). True if that env exists and its imports work."""
    if not SCENIC_PY.exists():
        print(f"\n[grn] SCENIC env not found ({SCENIC_PY.relative_to(ROOT).as_posix()}).\n{_ENV_HELP}")
        return False
    r = subprocess.run([str(SCENIC_PY), "-c", "import pyscenic.prune, pyscenic.aucell, arboreto.algo"],
                       capture_output=True, text=True)
    if r.returncode:
        print(f"\n[grn] SCENIC env is broken:\n{r.stderr.strip().splitlines()[-1]}\n{_ENV_HELP}")
        return False
    return True


def missing():
    return [(name, url) for name, url in RESOURCES if not (SCENIC_DIR / name).exists()]


def _download(name, url):
    """Writes to <name>.part first, so an interrupted download never looks like a finished file.
    If the connection drops, it retries and continues from the end of the .part file (also across runs)."""
    dest = SCENIC_DIR / name
    part = dest.with_name(dest.name + ".part")
    total = 0
    for attempt in range(1, DOWNLOAD_RETRIES + 1):
        have = part.stat().st_size if part.exists() else 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=DOWNLOAD_TIMEOUT) as r:
                if have and r.status != 206:   # server ignored the Range header: start over
                    have = 0
                if have:
                    print(f"  {name}: resuming at {have / 1e6:.0f} MB", flush=True)
                total = have + int(r.headers.get("Content-Length") or 0)
                done, next_pct = have, (have * 10 // total + 1) * 10 if total else 10
                with open(part, "ab" if have else "wb") as f:
                    while chunk := r.read(1 << 20):
                        f.write(chunk)
                        done += len(chunk)
                        if total > 10e6 and done * 100 >= next_pct * total:   # progress only for the big files
                            print(f"  {name}: {next_pct}% of {total / 1e6:.0f} MB", flush=True)
                            next_pct += 10
            break
        except urllib.error.HTTPError as e:
            if e.code == 416 and have:   # nothing left to fetch: .part is already complete
                break
            raise                        # 404 etc.: retrying won't help
        except OSError as e:             # dropped connection, timeout, reset by server
            if attempt == DOWNLOAD_RETRIES:
                raise
            print(f"  {name}: {e} - retrying in {5 * attempt}s ({attempt}/{DOWNLOAD_RETRIES - 1})", flush=True)
            time.sleep(5 * attempt)
    size = part.stat().st_size
    if total and size != total:
        raise IOError(f"{name}: got {size} of {total} bytes")
    part.replace(dest)


def ensure(ask=None):
    """True if every resource is in data/scenic/ (downloading the missing ones after a y/N), else False.
    `ask(question) -> bool` defaults to a terminal prompt."""
    todo = missing()
    if not todo:
        return True
    ask = ask or (lambda q: input(f"{q}\n[y/N] ").strip().lower() == "y")
    print(f"\n[grn] SCENIC resources missing in {SCENIC_DIR.relative_to(ROOT).as_posix()}/:")
    for name, _ in todo:
        print(f"  - {name}")
    if not ask(f"Download {len(todo)} file(s) (up to ~720 MB) from resources.aertslab.org?"):
        print("[grn] not downloaded. Run `python src/04_grn/scenic_resources.py` later, or put the files there by hand.")
        return False
    SCENIC_DIR.mkdir(parents=True, exist_ok=True)
    for name, url in todo:
        print(f"[grn] downloading {name}")
        try:
            _download(name, url)
        except Exception as e:   # network errors: report and let the caller skip the stage
            print(f"[grn] download failed: {e}")
            return False
    print("[grn] SCENIC resources ready.")
    return True


if __name__ == "__main__":
    ensure()
    env_ready()
