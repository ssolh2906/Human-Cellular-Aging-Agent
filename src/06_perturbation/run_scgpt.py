#ST
"""
In silico TF perturbation with the scGPT foundation model (zero-shot), for one cell type. Runs with .venv-scgpt.
Same cells, hub TFs, scoring and random-TF null as run_celloracle.py, so the two models can be compared TF by TF.

Method:
  1. Cells: the pseudotime stage's pseudotime_<tag>.h5ad (excluded donors already dropped), at most
     --max-cells-per-donor per donor. Raw counts of all genes are rebuilt from output/processed_h5ad.
  2. Each cell -> its top (--max-genes - 1) expressed genes in the scGPT vocabulary -> binned values -> the
     pretrained whole-human model -> <cls> cell embedding (L2-normalized, as scGPT does).
  3. Aging direction in embedding space: mean of young donors - mean of old donors (donor means first), on all
     donors and on healthy donors only.
  4. Perturb old cells: knockout removes the TF from the cell's input; over-expression puts it in the top bin.
     Shift = mean over old donors of (perturbed - original embedding). Score = cosine(shift, young - old).
  5. Same for --n-null random TFs (SCENIC TF list, not a hub, expressed in old cells): empirical p per hub.

Deterministic on purpose: scGPT samples genes at random when a cell has more than max_length genes and breaks
binning ties at random; both would add run-to-run noise larger than a one-gene perturbation. Here the gene set
is the top genes by count (ties by gene order) and ties go to the middle bin.

Device: CPU unless --device / SCGPT_DEVICE asks for the GPU; any CUDA problem (not usable, out of memory, a
kernel error mid-run) falls back to CPU, so the run always finishes (scgpt_model.pick_device).

  .venv-scgpt/bin/python src/06_perturbation/run_scgpt.py --input <pseudotime>/pseudotime_fibroblasts.h5ad \
      --cell-type fibroblasts --grn-dir <grn> --output <scgpt results> --exclude-samples Sample_1941
"""

# IMPORTS
import argparse
import json
import time
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import torch
from scipy import sparse

from scgpt_model import MODEL_DIR, model_ready, pick_device

try:
    from anndata.io import read_elem
except ImportError:
    from anndata.experimental import read_elem

ROOT = Path(__file__).resolve().parents[2]
EXPECTED_MODE = {"up_with_age": "knockout", "down_with_age": "overexpression"}
MODES = ("knockout", "overexpression")
SCORE_KEYS = ("all_donor_reversal_cosine", "healthy_donor_reversal_cosine")
SCORE_COLUMNS = ["cell_type", "TF", "perturbation", "direction_activity", "holds_healthy_only",
                 "n_old_cells", "n_cells_changed", "frac_old_cells_with_tf", "mean_shift_norm",
                 "all_donor_reversal_cosine", "healthy_donor_reversal_cosine"]
# Smaller defaults on CPU, where one embedding is ~100x slower than on a GPU
DEFAULTS = {"cuda": {"max_cells_per_donor": 100, "n_null": 100},
            "cpu": {"max_cells_per_donor": 30, "n_null": 30}}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", type=Path, required=True, help="pseudotime_<tag>.h5ad for one cell type")
    parser.add_argument("--cell-type", required=True, help="GRN cell-type tag, e.g. smooth_muscle_cells")
    parser.add_argument("--grn-dir", type=Path, required=True, help="folder with hub_tfs.csv")
    parser.add_argument("--output", type=Path, required=True, help="output folder")
    parser.add_argument("--processed-dir", type=Path, default=ROOT / "output" / "processed_h5ad")
    parser.add_argument("--model-dir", type=Path, default=MODEL_DIR)
    parser.add_argument("--tf-list", type=Path, default=ROOT / "data" / "scenic" / "allTFs_hg38.txt",
                        help="human TF symbols for the random-TF null (the SCENIC list)")
    parser.add_argument("--device", choices=["cpu", "auto", "cuda"], default=None,
                        help="default: $SCGPT_DEVICE, else cpu")
    parser.add_argument("--max-cells-per-donor", type=int, default=None, help="default 100 on GPU, 30 on CPU")
    parser.add_argument("--n-null", type=int, default=None, help="random TFs for the null; default 100 on GPU, 30 on CPU")
    parser.add_argument("--max-genes", type=int, default=1200, help="tokens per cell incl. <cls> (scGPT default 1200)")
    parser.add_argument("--batch-size", type=int, default=32)
    parser.add_argument("--seed", type=int, default=0, help="seed for cell subsampling and null TF choice")
    parser.add_argument("--exclude-samples", nargs="*", default=[],
                        help="Sample_<id> donors the pseudotime stage excluded; the run stops if any is in the input")
    return parser.parse_args()


def tag_to_label(tag):
    return tag.replace("_", " ")


def healthy_values(values):
    if pd.api.types.is_bool_dtype(values.dtype):
        return values.fillna(False).to_numpy(dtype=bool)
    if pd.api.types.is_numeric_dtype(values.dtype):
        return values.fillna(0).to_numpy() == 1
    return values.astype(str).str.strip().str.lower().isin({"true", "1", "yes", "healthy", "normal"}).to_numpy()


def read_h5_parts(path, parts):
    """Reads only the named parts with h5py: the files come from the main env's newer anndata, whose uns
    this env's anndata cannot always read. Read-only."""
    out = {}
    with h5py.File(path, "r") as handle:
        for part in parts:
            node = handle
            for key in part.split("/"):
                node = node[key]
            out[part] = read_elem(node)
    return out


# ---------- cells and counts

def load_cells(path, exclude, max_per_donor, seed):
    obs = read_h5_parts(path, ["obs"])["obs"]
    missing = {"sample", "age", "age_group", "healthy"} - set(obs.columns)
    if missing:
        raise ValueError(f"{path} obs lacks {sorted(missing)}")
    obs = obs.assign(sample=obs["sample"].astype(str), age_group=obs["age_group"].astype(str).str.lower(),
                     healthy=healthy_values(obs["healthy"]))
    bad = set(obs["sample"]) & set(exclude)
    if bad:
        raise ValueError(f"Input includes excluded donor(s): {sorted(bad)}")
    if set(obs["age_group"]) != {"young", "old"}:
        raise ValueError(f"age_group must be exactly young/old, got {sorted(set(obs['age_group']))}")
    rng = np.random.default_rng(seed)
    keep = []
    for _, rows in obs.groupby("sample", sort=True).indices.items():
        keep += sorted(rng.choice(rows, size=min(max_per_donor, len(rows)), replace=False).tolist())
    return obs.iloc[sorted(keep)].copy()


def load_counts(cells, processed_dir, vocab):
    """Raw counts (cells x genes in the vocabulary) for the chosen cells, from the all-gene processed files.
    Cell names are '<sample id>_<barcode>'; genes sharing a symbol are summed."""
    per_sample, found = {}, set()
    for sample, rows in cells.groupby("sample", sort=True).indices.items():
        sid = sample.replace("Sample_", "")
        path = processed_dir / f"{sample}_processed.h5ad"
        parts = read_h5_parts(path, ["obs", "var", "layers/counts"])
        barcodes = [n[len(sid) + 1:] if n.startswith(f"{sid}_") else n for n in cells.index[rows].astype(str)]
        loc = pd.Index(parts["obs"].index.astype(str)).get_indexer(barcodes)
        if (loc < 0).any():
            raise ValueError(f"{(loc < 0).sum()} cells of {sample} not found in {path}")
        symbols = parts["var"]["symbol"].fillna("").astype(str).to_numpy()
        in_vocab = np.array([s in vocab for s in symbols])
        found |= set(symbols[in_vocab])
        per_sample[sample] = (rows, sparse.csr_matrix(parts["layers/counts"])[loc][:, in_vocab], symbols[in_vocab])
    genes = np.array(sorted(found))
    pos = {g: i for i, g in enumerate(genes)}
    matrix = sparse.lil_matrix((len(cells), len(genes)), dtype=np.float32)
    for rows, counts, symbols in per_sample.values():
        cols = np.array([pos[s] for s in symbols])
        collapse = sparse.csr_matrix((np.ones(len(cols), np.float32), (np.arange(len(cols)), cols)),
                                     shape=(len(cols), len(genes)))
        matrix[rows] = counts @ collapse
    return genes, matrix.tocsr()


def top_tokens(counts, max_genes):
    """Per cell: (gene indices, counts) of its top max_genes-1 genes; ties broken by gene order (deterministic)."""
    out = []
    for i in range(counts.shape[0]):
        row = counts.getrow(i)
        idx, val = row.indices, row.data
        order = np.lexsort((idx, -val))[: max_genes - 1]
        out.append((idx[order], val[order]))
    return out


def perturb(tokens, tf, mode):
    """Returns (gene indices, counts, changed). Knockout drops the TF; over-expression sets it above the cell's
    maximum (top bin), adding it if absent."""
    idx, val = tokens
    hit = np.flatnonzero(idx == tf)
    if mode == "knockout":
        if not hit.size:
            return idx, val, False
        return np.delete(idx, hit), np.delete(val, hit), True
    top = float(val.max()) + 1 if val.size else 1.0
    if hit.size:
        val = val.copy()
        val[hit] = top
        return idx, val, True
    return np.append(idx, tf), np.append(val, top), True


def binning(values, n_bins):
    """scGPT's binning (quantile edges of the nonzero values), with ties sent to the middle bin instead of a
    random one."""
    if values.size == 0:
        return values.astype(np.float32)
    edges = np.quantile(values, np.linspace(0, 1, n_bins - 1))
    left, right = np.digitize(values, edges), np.digitize(values, edges, right=True)
    return np.ceil((left + right) / 2).astype(np.float32)


# ---------- model

class Embedder:
    """Loads the pretrained model and embeds token sets. On a CUDA error it retries with a smaller batch (out of
    memory) or moves to CPU, so the run never stops because of the GPU."""

    def __init__(self, model_dir, device, batch_size):
        from scgpt.model import TransformerModel
        from scgpt.tokenizer import GeneVocab
        from scgpt.utils import load_pretrained

        model_dir = Path(model_dir)
        self.config = json.loads((model_dir / "args.json").read_text())
        vocab = GeneVocab.from_file(model_dir / "vocab.json")
        for tok in ("<pad>", "<cls>", "<eoc>"):
            if tok not in vocab:
                vocab.append_token(tok)
        self.vocab = vocab
        self.pad_id = vocab[self.config.get("pad_token", "<pad>")]
        self.cls_id = vocab["<cls>"]
        self.pad_value = self.config.get("pad_value", -2)
        self.n_bins = int(self.config.get("n_bins", 51))
        self.model = TransformerModel(
            ntoken=len(vocab), d_model=self.config["embsize"], nhead=self.config["nheads"],
            d_hid=self.config["d_hid"], nlayers=self.config["nlayers"],
            nlayers_cls=self.config.get("n_layers_cls", 3), n_cls=1, vocab=vocab,
            dropout=self.config.get("dropout", 0.2), pad_token=self.config.get("pad_token", "<pad>"),
            pad_value=self.pad_value, do_mvc=True, do_dab=False, use_batch_labels=False,
            domain_spec_batchnorm=False, explicit_zero_prob=False, use_fast_transformer=False, pre_norm=False)
        state = torch.load(model_dir / "best_model.pt", map_location="cpu")
        load_pretrained(self.model, state, verbose=False)
        self.model.eval()
        self.device = device
        self.batch_size = batch_size
        self.fallback_note = ""
        torch.backends.cuda.matmul.allow_tf32 = False   # small shifts must not drown in TF32 rounding
        torch.backends.cudnn.allow_tf32 = False
        self._to(device)

    def _to(self, device):
        self.model.to(device)
        self.device = device

    def _batch(self, token_sets, gene_ids):
        n = max(len(t[0]) for t in token_sets) + 1
        genes = np.full((len(token_sets), n), self.pad_id, dtype=np.int64)
        vals = np.full((len(token_sets), n), self.pad_value, dtype=np.float32)
        for i, (idx, val) in enumerate(token_sets):
            genes[i, 0] = self.cls_id
            genes[i, 1:len(idx) + 1] = gene_ids[idx]
            vals[i, 1:len(idx) + 1] = binning(val, self.n_bins)
        genes, vals = torch.from_numpy(genes).to(self.device), torch.from_numpy(vals).to(self.device)
        with torch.no_grad():
            out = self.model._encode(genes, vals, src_key_padding_mask=genes.eq(self.pad_id))[:, 0, :]
        out = out.float().cpu().numpy()
        return out / np.linalg.norm(out, axis=1, keepdims=True)

    def embed(self, token_sets, gene_ids):
        out, i = [], 0
        while i < len(token_sets):
            chunk = token_sets[i:i + self.batch_size]
            try:
                out.append(self._batch(chunk, gene_ids))
                i += len(chunk)
            except Exception as e:  # GPU trouble only; a CPU error is a real bug and is raised
                if self.device.type != "cuda":
                    raise
                torch.cuda.empty_cache()
                if isinstance(e, torch.cuda.OutOfMemoryError) and self.batch_size > 1:
                    self.batch_size = max(1, self.batch_size // 2)
                    warnings.warn(f"CUDA out of memory, batch size -> {self.batch_size}")
                else:
                    self.fallback_note = f"moved to CPU mid-run after a CUDA error: {e}"
                    warnings.warn(self.fallback_note)
                    self._to(torch.device("cpu"))
        return np.vstack(out) if out else np.zeros((0, self.config["embsize"]), np.float32)


# ---------- scoring

def cosine(a, b):
    den = np.linalg.norm(a) * np.linalg.norm(b)
    return float(a @ b / den) if den > 0 else np.nan


def empirical(observed, null):
    null = np.asarray(null, float)
    null = null[np.isfinite(null)]
    if not np.isfinite(observed) or not null.size:
        return np.nan, np.nan, 0
    return float((1 + np.sum(null >= observed)) / (null.size + 1)), float(100 * np.mean(null < observed)), int(null.size)


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q = p[ok]
        order = np.argsort(q)
        ranked = np.minimum.accumulate((q[order] * len(q) / np.arange(1, len(q) + 1))[::-1])[::-1]
        adj = np.empty_like(q)
        adj[order] = np.minimum(ranked, 1.0)
        out[ok] = adj
    return out


class Scorer:
    """Aging direction from the original embeddings, and the reversal score of one perturbation."""

    def __init__(self, cells, base):
        self.cells, self.base = cells, base
        donors = cells.drop_duplicates("sample").set_index("sample")
        means = {s: base[cells["sample"].to_numpy() == s].mean(axis=0) for s in donors.index}
        young = [s for s in donors.index if donors.at[s, "age_group"] == "young"]
        self.old = [s for s in donors.index if donors.at[s, "age_group"] == "old"]
        self.healthy_old = [s for s in self.old if donors.at[s, "healthy"]]
        healthy_young = [s for s in young if donors.at[s, "healthy"]]
        self.sig_all = np.mean([means[s] for s in young], 0) - np.mean([means[s] for s in self.old], 0)
        self.sig_healthy = (np.mean([means[s] for s in healthy_young], 0)
                            - np.mean([means[s] for s in self.healthy_old], 0)
                            if healthy_young and self.healthy_old else None)
        self.n_young, self.n_healthy_young = len(young), len(healthy_young)
        self.old_rows = np.flatnonzero(cells["age_group"].to_numpy() == "old")

    def score(self, changed_rows, perturbed):
        """changed_rows: positions in cells; perturbed: their new embeddings. Unchanged cells shift by 0."""
        delta = np.zeros_like(self.base)
        if len(changed_rows):
            delta[changed_rows] = perturbed - self.base[changed_rows]
        samples = self.cells["sample"].to_numpy()
        donor_shift = {s: delta[samples == s].mean(axis=0) for s in self.old}
        effect = np.mean([donor_shift[s] for s in self.old], axis=0)
        healthy = (cosine(np.mean([donor_shift[s] for s in self.healthy_old], 0), self.sig_healthy)
                   if self.sig_healthy is not None else np.nan)
        return effect, cosine(effect, self.sig_all), healthy


def run_one(tf_idx, mode, tokens, scorer, embedder, gene_ids):
    rows, new = [], []
    for r in scorer.old_rows:
        idx, val, changed = perturb(tokens[r], tf_idx, mode)
        if changed:
            rows.append(r)
            new.append((idx, val))
    if not rows:
        return None
    effect, cos_all, cos_healthy = scorer.score(np.array(rows), embedder.embed(new, gene_ids))
    return {"n_old_cells": len(scorer.old_rows), "n_cells_changed": len(rows),
            "mean_shift_norm": float(np.linalg.norm(effect)),
            "all_donor_reversal_cosine": cos_all, "healthy_donor_reversal_cosine": cos_healthy}, effect


def vs_null_table(scores, null, cell_type):
    rows = []
    for tf, group in scores.groupby("TF", sort=False):
        first, by_mode = group.iloc[0], group.set_index("perturbation")
        expected = EXPECTED_MODE.get(str(first["direction_activity"]))
        row = {"cell_type": cell_type, "TF": tf, "direction_activity": first["direction_activity"],
               "holds_healthy_only": first["holds_healthy_only"], "expected_mode": expected,
               "frac_old_cells_with_tf": first["frac_old_cells_with_tf"]}
        for key in SCORE_KEYS:
            short = "all" if key.startswith("all") else "healthy"
            observed = float(by_mode.loc[expected, key]) if expected in by_mode.index else np.nan
            p, pct, n = empirical(observed, null.loc[null["perturbation"] == expected, key])
            row.update({f"{short}_expected_cosine": observed, f"{short}_expected_null_percentile": pct,
                        f"{short}_expected_empirical_p": p, f"{short}_n_null": n})
        rows.append(row)
    table = pd.DataFrame(rows)
    if not table.empty:
        for short in ("all", "healthy"):
            table[f"{short}_expected_bh_within_type"] = bh(table[f"{short}_expected_empirical_p"])
    return table


def main():
    args = parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    tag, label = args.cell_type, tag_to_label(args.cell_type)
    t0 = time.time()
    out = {name: args.output / f"scgpt_{name}_{tag}.csv" for name in ("scores", "null_scores", "vs_null", "skipped", "run_summary")}

    if not model_ready(args.model_dir):
        raise SystemExit(f"scGPT model files missing in {args.model_dir}; run src/06_perturbation/scgpt_model.py")
    device, device_note = pick_device(args.device)
    kind = "cuda" if device.type == "cuda" else "cpu"
    max_cells = args.max_cells_per_donor or DEFAULTS[kind]["max_cells_per_donor"]
    n_null = args.n_null if args.n_null is not None else DEFAULTS[kind]["n_null"]
    print(f"[device] {device_note} | cells/donor {max_cells} | null TFs {n_null}")

    hubs = pd.read_csv(args.grn_dir / "hub_tfs.csv")
    hubs = hubs[hubs["cell_types"].astype(str).str.strip() == label].drop_duplicates("TF")
    summary = {"cell_type": label, "device": device_note, "model_dir": str(args.model_dir),
               "max_genes": args.max_genes, "max_cells_per_donor": max_cells, "n_null_requested": n_null,
               "seed": args.seed, "n_hubs": len(hubs)}
    skipped = []
    if hubs.empty:
        print(f"[skip] no hub TFs for {label}")
        for name, cols in (("scores", SCORE_COLUMNS), ("null_scores", SCORE_COLUMNS), ("vs_null", ["cell_type", "TF"])):
            pd.DataFrame(columns=cols).to_csv(out[name], index=False)
        pd.DataFrame(columns=["TF", "reason"]).to_csv(out["skipped"], index=False)
        pd.DataFrame([summary]).to_csv(out["run_summary"], index=False)
        return

    embedder = Embedder(args.model_dir, device, args.batch_size)
    cells = load_cells(args.input, args.exclude_samples, max_cells, args.seed)
    genes, counts = load_counts(cells, args.processed_dir, embedder.vocab)
    gene_ids = np.array([embedder.vocab[g] for g in genes], dtype=np.int64)
    gene_pos = {g: i for i, g in enumerate(genes)}
    tokens = top_tokens(counts, args.max_genes)
    print(f"[cells] {len(cells)} cells from {cells['sample'].nunique()} donors; {len(genes)} vocab genes; "
          f"median tokens/cell {int(np.median([len(t[0]) for t in tokens]))}")

    base = embedder.embed(tokens, gene_ids)
    scorer = Scorer(cells, base)
    print(f"[donors] young {scorer.n_young} (healthy {scorer.n_healthy_young}), old {len(scorer.old)} "
          f"(healthy {len(scorer.healthy_old)})")
    old_tokens = [set(tokens[r][0].tolist()) for r in scorer.old_rows]

    def frac_with(tf_idx):
        return float(np.mean([tf_idx in s for s in old_tokens]))

    score_rows = []
    for _, hub in hubs.iterrows():
        tf = str(hub["TF"]).strip()
        if tf not in gene_pos:
            skipped.append({"TF": tf, "reason": "not in the scGPT vocabulary or not expressed in these cells"})
            continue
        frac = frac_with(gene_pos[tf])
        effects = {}
        for mode in MODES:
            res = run_one(gene_pos[tf], mode, tokens, scorer, embedder, gene_ids)
            if res is None:
                skipped.append({"TF": tf, "reason": f"{mode}: TF not among any old cell's input genes"})
                continue
            row, effects[mode] = res
            score_rows.append({"cell_type": label, "TF": tf, "perturbation": mode,
                               "direction_activity": hub["direction_activity"],
                               "holds_healthy_only": hub["holds_healthy_only"],
                               "frac_old_cells_with_tf": frac, **row})
            print(f"[hub] {tf} {mode}: cos all {row['all_donor_reversal_cosine']:.3f}, "
                  f"healthy {row['healthy_donor_reversal_cosine']:.3f} ({row['n_cells_changed']} cells changed)")
    scores = pd.DataFrame(score_rows, columns=SCORE_COLUMNS)
    scores.to_csv(out["scores"], index=False)

    # Null: random TFs present in at least one old cell's input, not hubs of this cell type
    tf_list = set(args.tf_list.read_text().split()) if args.tf_list.is_file() else set()
    if not tf_list:
        warnings.warn(f"TF list {args.tf_list} missing; null is empty")
    hub_set = set(hubs["TF"].astype(str).str.strip())
    present = set().union(*old_tokens) if old_tokens else set()
    pool = sorted(g for g in tf_list - hub_set if g in gene_pos and gene_pos[g] in present)
    rng = np.random.default_rng(args.seed)
    null_tfs = list(rng.choice(pool, size=min(n_null, len(pool)), replace=False)) if pool else []
    print(f"[null] {len(null_tfs)} random TFs from a pool of {len(pool)}")
    null_rows = []
    for k, tf in enumerate(null_tfs, 1):
        for mode in MODES:
            res = run_one(gene_pos[tf], mode, tokens, scorer, embedder, gene_ids)
            if res is not None:
                null_rows.append({"cell_type": label, "TF": tf, "perturbation": mode,
                                  "frac_old_cells_with_tf": frac_with(gene_pos[tf]), **res[0]})
        if k % 10 == 0 or k == len(null_tfs):
            pd.DataFrame(null_rows).reindex(columns=SCORE_COLUMNS).to_csv(out["null_scores"], index=False)
            print(f"[null] {k}/{len(null_tfs)} ({time.time() - t0:.0f}s)")
    null = pd.DataFrame(null_rows).reindex(columns=SCORE_COLUMNS)
    null.to_csv(out["null_scores"], index=False)

    vs_null_table(scores, null, label).to_csv(out["vs_null"], index=False)
    pd.DataFrame(skipped, columns=["TF", "reason"]).to_csv(out["skipped"], index=False)
    summary.update({"n_cells": len(cells), "n_donors": cells["sample"].nunique(), "n_vocab_genes": len(genes),
                    "n_young_donors": scorer.n_young, "n_old_donors": len(scorer.old),
                    "n_healthy_young_donors": scorer.n_healthy_young, "n_healthy_old_donors": len(scorer.healthy_old),
                    "n_hubs_simulated": int(scores["TF"].nunique()), "n_null_tfs": len(null_tfs),
                    "n_null_pool": len(pool), "device_end": str(embedder.device),
                    "device_fallback": embedder.fallback_note, "seconds": round(time.time() - t0)})
    pd.DataFrame([summary]).to_csv(out["run_summary"], index=False)
    print(f"[done] {label}: {summary['n_hubs_simulated']} hubs, {len(null_tfs)} null TFs, "
          f"{summary['seconds']}s on {embedder.device}")


if __name__ == "__main__":
    main()
