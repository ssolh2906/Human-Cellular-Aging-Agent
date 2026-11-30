#ST
"""
SCENIC resource files for the grn stage (TF list, motif annotation, cisTarget ranking databases, ~720 MB).

run.py calls ensure() before the grn stage starts: if a file is missing it asks y/N on the terminal and downloads it
to data/scenic/, so the agent never downloads anything itself. Can also be run on its own:
  python src/04_grn/scenic_resources.py
"""

# IMPORTS
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCENIC_DIR = ROOT / "data" / "scenic"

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


def missing():
    return [(name, url) for name, url in RESOURCES if not (SCENIC_DIR / name).exists()]


def _download(name, url):
    """Writes to <name>.part first, so an interrupted download never looks like a finished file."""
    dest = SCENIC_DIR / name
    part = dest.with_name(dest.name + ".part")
    with urllib.request.urlopen(url, timeout=60) as r, open(part, "wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        done, next_pct = 0, 10
        while chunk := r.read(1 << 20):
            f.write(chunk)
            done += len(chunk)
            if total > 10e6 and done * 100 >= next_pct * total:   # progress only for the big files
                print(f"  {name}: {next_pct}% of {total / 1e6:.0f} MB", flush=True)
                next_pct += 10
    if total and done != total:
        raise IOError(f"{name}: got {done} of {total} bytes")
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
