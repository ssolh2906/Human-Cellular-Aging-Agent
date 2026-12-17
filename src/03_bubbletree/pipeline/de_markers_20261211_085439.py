#ST
# Agent-generated final script for stage 'de_markers', run 20261211_085439.
# Results: analysis_results/de_markers_20261211_085439
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261211_085439.py

import os, sys, json, gc, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy.stats import spearmanr
import bubbletree as bt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "src/08_report")
from gene_map import add_gene_info
import figures as rf

TREE_DIR = "analysis/bubbletree_20261211_085335"
BT_RES = "analysis_results/bubbletree_20261211_085325"
OUT = "analysis_results/de_markers_20261211_085439/"
os.makedirs(OUT, exist_ok=True)
trees = bt.load_trees(TREE_DIR); print("run_dir:", TREE_DIR)
samples = sorted(trees)

markers = {
 "cardiomyocytes": ["TNNT2","MYH7","MYBPC3","ACTC1","TTN","RYR2","NPPA","MYL7"],
 "fibroblasts": ["DCN","LUM","COL1A1","COL1A2","PDGFRA","FBLN1"],
 "pericytes": ["RGS5","PDGFRB","KCNJ8","ABCC9","NOTCH3"],
 "smooth muscle cells": ["ACTA2","MYH11","TAGLN","CNN1","DES"],
 "endocardial cells": ["NPR3","SMOC1","PECAM1","VWF","CDH5","EMCN"],
 "macrophages": ["CD68","CD163","MRC1","C1QA","C1QB","F13A1"],
 "monocytes": ["FCN1","S100A8","S100A9","VCAN","CD14"],
 "b cells": ["MS4A1","CD79A","CD79B","CD19"],
 "t cells": ["CD3E","CD3D","CD2","IL7R","TRAC"],
 "nk cells": ["NKG7","GNLY","KLRD1","PRF1"],
 "mast cells": ["KIT","TPSAB1","CPA3","MS4A2"],
 "neurons": ["NRXN1","PLP1","S100B","CDH19","SOX10"],
 "adipocytes": ["ADIPOQ","PLIN1","CIDEA","LEP","GPAM"],
 "lymphatic cells": ["PROX1","CCL21","MMRN1","FLT4","TBX1"],
}
allm = sorted({g for v in markers.values() for g in v})

meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
meta = meta[meta.tissue == "heart"].copy(); meta["sample"] = "Sample_" + meta.sample_id.astype(str)
meta = meta.set_index("sample")
ag = pd.read_csv(BT_RES + "/age_groups.csv").set_index("sample")
meta["age_group"] = ag.age_group; meta["age_n"] = meta.age.astype(float)
healthy = list(meta.index[meta.disease_status == "normal"])
alld = [s for s in samples if s in meta.index]
print(meta[["age", "age_group", "disease_status"]].sort_values("age"))
print("healthy young", [s for s in healthy if meta.age_group[s] == "young"], "old", [s for s in healthy if meta.age_group[s] == "old"])

# ---- per-sample: cluster marker means, cluster counts sums, QC
store = {}
for s in alld:
    a = sc.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad")
    add_gene_info(a)
    sym = a.var.symbol.astype(str).values
    cl = a.obs.leiden.astype(str).values
    cats = sorted(set(cl), key=int)
    C = sp.csr_matrix(a.layers["counts"]); X = sp.csr_matrix(a.X)
    idx = {g: np.where(sym == g)[0] for g in allm}
    mk = pd.DataFrame(index=cats, columns=allm, dtype=float)
    sums, n, qc = {}, {}, {}
    for c in cats:
        m = cl == c
        for g in allm:
            if len(idx[g]): mk.loc[c, g] = X[m][:, idx[g][0]].mean()
        sums[c] = np.asarray(C[m].sum(0)).ravel(); n[c] = int(m.sum())
        qc[c] = (a.obs.total_counts[m].mean(), a.obs.pct_counts_is_mt[m].mean(), a.obs.doublet_score[m].mean())
    store[s] = dict(mk=mk, sums=sums, n=n, qc=qc, genes=a.var_names.values.copy())
    del a, C, X; gc.collect()

# ---- step 1: label bubbles
rows = []
for s in alld:
    mk = store[s]["mk"].copy(); mk["sample"] = s; mk["bubble"] = mk.index; rows.append(mk)
P = pd.concat(rows, ignore_index=True)
P["n"] = [store[r["sample"]]["n"][r["bubble"]] for _, r in P.iterrows()]
P["tc"] = [store[r["sample"]]["qc"][r["bubble"]][0] for _, r in P.iterrows()]
P["mt"] = [store[r["sample"]]["qc"][r["bubble"]][1] for _, r in P.iterrows()]
P["dbl"] = [store[r["sample"]]["qc"][r["bubble"]][2] for _, r in P.iterrows()]
M0 = P[allm].fillna(0)
den = M0[P.n >= 30].quantile(0.99).clip(lower=0.5)
S = (M0 / den).clip(0, 1)
vsc = pd.DataFrame({ct: S[gl].mean(axis=1) for ct, gl in markers.items()})
endo_pan = S[["PECAM1", "VWF", "CDH5", "EMCN"]].mean(axis=1)
endo_sub = S[["NPR3", "SMOC1"]].mean(axis=1)
vsc["endothelial cells"] = endo_pan
base = [c for c in markers if c != "endocardial cells"] + ["endothelial cells"]
vb = vsc[base]
P["best"] = vb.idxmax(axis=1); srt = np.sort(vb.values, axis=1)
P["best_score"] = srt[:, -1]; P["margin"] = srt[:, -1] - srt[:, -2]
P["endo_sub"] = endo_sub
def lab(r):
    if r.best_score < 0.3 or r.margin < 0.05: return "unknown"
    if r.best == "endothelial cells": return "endocardial cells" if r.endo_sub >= 0.4 else "endothelial cells"
    return r.best
P["cell_type"] = P.apply(lab, axis=1)
def flag(r):
    f = []
    if r.cell_type == "unknown": f.append("no_clear_markers")
    elif r.best_score < 0.4 or r.margin < 0.1: f.append("low_confidence/possibly_mixed")
    if r.tc < 1250: f.append("low_counts")
    if r.mt > 3: f.append("high_mt")
    if r.dbl > 0.2: f.append("doublet_like")
    return ";".join(f)
P["flag"] = P.apply(flag, axis=1)
def mus(r):
    ct = r.best if r.cell_type == "unknown" else r.cell_type
    if ct == "endocardial cells": gl = ["PECAM1", "VWF", "CDH5", "EMCN", "NPR3", "SMOC1"]
    elif ct == "endothelial cells": gl = ["PECAM1", "VWF", "CDH5", "EMCN"]
    else: gl = markers[ct]
    return ",".join([g for g in gl if r[g] > 0.2] or gl[:3])
P["markers_used"] = P.apply(mus, axis=1)
L = P[["sample", "bubble", "cell_type", "n", "markers_used", "best_score", "margin", "flag"]].rename(columns={"n": "n_cells"})
L.insert(1, "tissue", "heart"); L.to_csv(OUT + "celltype_labels.csv", index=False)
lab_map = {(r["sample"], r.bubble): r.cell_type for _, r in P.iterrows()}
cts = sorted(set(P.cell_type) - {"unknown"})

# write cell_type to processed files
for s in alld:
    f = f"output/processed_h5ad/{s}_processed.h5ad"
    a = sc.read_h5ad(f)
    a.obs["cell_type"] = pd.Categorical(a.obs.leiden.astype(str).map(lambda c: lab_map[(s, c)]))
    a.write_h5ad(f); del a; gc.collect()

# ---- step 2: pseudobulk
allg = sorted(set().union(*[set(store[s]["genes"]) for s in alld]))
gi = {g: i for i, g in enumerate(allg)}
pb, ncell = {}, {}
for s in alld:
    for c, v in store[s]["sums"].items():
        ct = lab_map[(s, c)]
        x = np.zeros(len(allg)); x[[gi[g] for g in store[s]["genes"]]] = v
        pb[(s, ct)] = pb.get((s, ct), 0) + x
        ncell[(s, ct)] = ncell.get((s, ct), 0) + store[s]["n"][c]
print("dropped (<20 cells):", [(k, v) for k, v in ncell.items() if v < 20])
cpm = {k: v / v.sum() * 1e6 for k, v in pb.items()}
gm = pd.read_csv("data/broad/gene_map.tsv", sep="\t")
sym_map = gm.drop_duplicates("gene_id").set_index("gene_id").symbol
symb = pd.Series([sym_map.get(g, g) for g in allg], index=allg)
tag = lambda ct: ct.replace(" ", "_")

# ---- step 3: PyDESeq2
def run_de(ct, donors):
    d = [s for s in donors if (s, ct) in ncell and ncell[(s, ct)] >= 20]
    m = meta.loc[d, ["age_group"]].copy()
    ny = int((m.age_group == "young").sum()); no = int((m.age_group == "old").sum())
    if ny < 2 or no < 2: return None
    C = pd.DataFrame(np.vstack([pb[(s, ct)] for s in d]).astype(int), index=d, columns=allg)
    C = C.loc[:, C.sum() >= 10]
    dds = DeseqDataSet(counts=C, metadata=m, design="~age_group", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True); st.summary()
    r = st.results_df.copy(); r["symbol"] = symb[r.index].values; r["n_young"] = ny; r["n_old"] = no
    return r
DE = {}
for ct in cts:
    for nm, don in [("all", alld), ("healthy", healthy)]:
        r = run_de(ct, don)
        if r is None:
            print("skipped", ct, nm); continue
        DE[(ct, nm)] = r
        r.to_csv(OUT + f"de_heart_{tag(ct)}" + ("_healthy" if nm == "healthy" else "") + ".csv", index_label="gene_id")
tested = [ct for ct in cts if (ct, "all") in DE]

# ---- step 4: age markers
rows = []
for ct in tested:
    a_ = DE[(ct, "all")]; h_ = DE.get((ct, "healthy"))
    for g, r in a_.iterrows():
        h = h_.loc[g] if (h_ is not None and g in h_.index) else None
        rows.append(dict(gene_id=g, symbol=r.symbol, cell_type=ct, lfc_all=r.log2FoldChange, p_all=r.pvalue, padj_all=r.padj,
                         lfc_h=np.nan if h is None else h.log2FoldChange, p_h=np.nan if h is None else h.pvalue,
                         padj_h=np.nan if h is None else h.padj))
A = pd.DataFrame(rows)
A["same"] = np.sign(A.lfc_all) == np.sign(A.lfc_h)
cand = ((A.padj_all < 0.1) | (A.padj_h < 0.1) | ((A.p_all < 0.01) & (A.lfc_all.abs() > 0.5) & A.same & (A.p_h < 0.05)))
C = A[cand].copy(); C["dir"] = np.where(C.lfc_all > 0, "up", "down")
C = C[~C.symbol.isin({"XIST", "KDM5D"}) & ~C.symbol.str.startswith("ENSG")].copy()
cat = {}
def setc(c, gl):
    for g in gl.split(): cat[g] = c
setc("senescence", "MIR34AHG PTCHD4 EDA2R")
setc("inflammation/SASP", "S100A9 PLA2G2A CFH IL4R CCL21 NLRP1 LITAF TNFRSF11B CSF3R CD38 SOCS2 AREG NFIL3 TRGC2 SLFN13 DOCK8 PSTPIP2")
setc("stress/dysfunction", "ATF3 FOSL2 JUND NR4A1 NR4A2 NR4A3 DUSP2 ERRFI1 GPX3 FTL NDRG1 POSTN TNC GSTA4 PLK2 HIGD1B FAM162B")
setc("metabolism/OXPHOS", "COX7B ACADVL COA6 COQ7 COQ10A PPARGC1B PDK3 CD36 FABP4 SC5D GATM MTHFD1L PSAT1 AK4 ELOVL7 ALDH1A1 GALT UAP1 PAPSS2 APOC1 FMO2 CYP7B1 PGRMC1")
setc("proteostasis", "HSPB1 CRYAB FBXO32 FBXO10 FBXO34 UBE2QL1 USP53 KLHL23 STX16 RAB1A")
def spear(gid, ct, don):
    d = [s for s in don if (s, ct) in ncell and ncell[(s, ct)] >= 20]
    if len(d) < 4: return np.nan
    x = [cpm[(s, ct)][gi[gid]] for s in d]
    if np.std(x) == 0: return np.nan
    return spearmanr([meta.age_n[s] for s in d], x)[0]
def share(gid, ct):
    d = [s for s in alld if (s, ct) in ncell and ncell[(s, ct)] >= 20]
    x = pd.Series({s: cpm[(s, ct)][gi[gid]] for s in d}); g = pd.Series({s: meta.age_group[s] for s in d})
    hi = x.groupby(g).mean().idxmax(); xx = x[g == hi]
    return xx.max() / xx.sum() if xx.sum() > 0 else np.nan
C["rho_all"] = [spear(r.gene_id, r.cell_type, alld) for _, r in C.iterrows()]
C["rho_h"] = [spear(r.gene_id, r.cell_type, healthy) for _, r in C.iterrows()]
C["holds_h"] = C.same & ((C.p_h < 0.05) | (C.padj_h < 0.1))
rows = []
for (sym, d), g in C.groupby(["symbol", "dir"]):
    g = g.sort_values("p_all"); b = g.iloc[0]; sgn = 1 if d == "up" else -1
    rows.append(dict(tissue="heart", symbol=sym, gene_id=b.gene_id, direction=d, category=cat.get(sym, "other"),
        cell_types=";".join(g.cell_type), n_celltypes=len(g), best_cell_type=b.cell_type,
        lfc_all=b.lfc_all, p_all=b.p_all, padj_all=b.padj_all, lfc_healthy=b.lfc_h, p_healthy=b.p_h, padj_healthy=b.padj_h,
        holds_healthy_only=bool(b.holds_h), celltypes_holding_healthy=";".join(g[g.holds_h].cell_type),
        spearman_age_all=b.rho_all, spearman_age_healthy=b.rho_h,
        continuous_age_ok=bool(np.sign(b.rho_all) == sgn and abs(b.rho_all) >= 0.5),
        top_donor_share=share(b.gene_id, b.cell_type)))
M = pd.DataFrame(rows)
M["single_donor_driven"] = M.top_donor_share > 0.6
M["sig_padj05_all"] = M.padj_all < 0.05
M["robust"] = M.holds_healthy_only & (M.n_celltypes >= 2) & M.continuous_age_ok & ~M.single_donor_driven
M = M.sort_values(["direction", "robust", "n_celltypes", "p_all"], ascending=[True, False, False, True])
M.to_csv(OUT + "age_markers.csv", index=False)

# ---- step 5: figures + donor CPM table
vals = []
for ct in tested:
    r = DE[(ct, "all")]
    r = r[(r.baseMean >= 5) & r.pvalue.notna() & ~r.symbol.str.startswith("ENSG")].sort_values("pvalue").head(6)
    don = [s for s in alld if (s, ct) in ncell and ncell[(s, ct)] >= 20]
    for gid, rr in r.iterrows():
        for s in don:
            vals.append(dict(sample=s, tissue="heart", cell_type=ct, gene=rr.symbol, value=cpm[(s, ct)][gi[gid]]))
V = pd.DataFrame(vals); V.to_csv(OUT + "donor_cpm_top_genes.csv", index=False)
donors = rf.load_donors(tissue="heart", age_groups=rf.read_age_groups(BT_RES))
rf.fig_celltype_composition(pd.read_csv(OUT + "celltype_labels.csv"), donors, OUT + "fig3_celltype_composition_heart.png")
for ct in tested:
    rf.fig_volcano(DE[(ct, "all")].copy(), f"heart {ct}", OUT + f"fig4_volcano_heart_{tag(ct)}.png")
    rf.fig_genes_by_age(V[V.cell_type == ct], donors, f"heart {ct}", OUT + f"fig5_genes_heart_{tag(ct)}.png")
print("done")
