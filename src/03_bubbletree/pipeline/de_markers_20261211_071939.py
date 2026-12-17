#ST
# Agent-generated final script for stage 'de_markers', run 20261211_071939.
# Results: analysis_results/de_markers_20261211_071939
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261211_071939.py

import os, re, json, gc, fnmatch, sys, warnings
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy.stats import spearmanr
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from gene_map import add_gene_info
import bubbletree as bt
sys.path.insert(0, "src/08_report"); import figures as rf
warnings.filterwarnings("ignore")

OUT = "analysis_results/de_markers_20261211_071939"
BT = "analysis_results/bubbletree_20261211_071828"
os.makedirs(OUT, exist_ok=True)
TISSUE = "brain"
run_dir = bt.latest_run_dir(); print("tree run_dir:", run_dir)
trees = bt.load_trees(run_dir)

meta = {f"Sample_{m['sample_id']}": m for m in json.load(open("data/broad/metadata.json")) if m["tissue"] == TISSUE}
ag = pd.read_csv(f"{BT}/age_groups.csv").set_index("sample")
md = pd.DataFrame(meta).T; md["age"] = md.age.astype(float)
md["age_group"] = ag.age_group; md["healthy"] = md.disease_status == "healthy"
print(md[["age", "disease_status", "age_group"]].sort_values("age"))
for s in meta:
    if s not in trees: print("missing tree", s)

markers = {
 "astrocytes": ["GFAP","SLC1A2","SLC1A3","GJA1","ALDH1L1","ADGRV1","AQP4"],
 "oligodendrocytes": ["MBP","PLP1","MOBP","MOG","MAG","CNP","ST18"],
 "oligodendrocyte progenitor cells": ["PDGFRA","VCAN","CSPG4","OLIG1","OLIG2","PCDH15"],
 "neurons": ["SNAP25","RBFOX3","SYT1","SLC17A7","GAD1","GAD2","NRGN","STMN2","CAMK2A"],
 "phagocytes": ["CSF1R","P2RY12","CD74","C3","CD14","MRC1","CX3CR1","CTSS","DOCK8","APBB1IP"],
 "endothelial cells": ["CLDN5","FLT1","VWF","PECAM1","ABCB1"],
 "stromal cells": ["DCN","COL1A2","PDGFRB","LAMA2","RGS5","COL1A1"],
 "t cells": ["CD3E","CD2","IL7R","CD3D","SKAP1","CD247"],
 "b cells": ["MS4A1","CD79A","CD79B","CD19","IGKC"],
}
allm = sorted({g for v in markers.values() for g in v})

# ---- pass over samples: per-bubble marker means, summed counts, QC
bub_expr, bub_counts, bub_qc = {}, {}, {}; id2sym = {}
for s in meta:
    a = sc.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad"); add_gene_info(a)
    sy = a.var["symbol"].values; ids = a.var_names.values; id2sym.update(dict(zip(ids, sy)))
    cl = a.obs["leiden"].astype(str).values
    idx = {g: np.where(sy == g)[0][0] for g in allm if (sy == g).any()}
    X, C = a.X, a.layers["counts"]
    for b in sorted(set(cl), key=int):
        m = cl == b
        Xb = X[m][:, list(idx.values())]; Xb = Xb.toarray() if sp.issparse(Xb) else Xb
        bub_expr[(s, b)] = pd.Series(Xb.mean(0), index=list(idx))
        bub_counts[(s, b)] = pd.Series(np.asarray(C[m].sum(0)).ravel(), index=ids)
        bub_qc[(s, b)] = dict(n=int(m.sum()), tc=a.obs.total_counts[m].mean(), mt=a.obs.pct_counts_is_mt[m].mean())
    del a, X, C; gc.collect()
E = pd.DataFrame(bub_expr).T; Q = pd.DataFrame(bub_qc).T
Z = (E - E.mean()) / E.std()
S = pd.DataFrame({ct: Z[[g for g in gs if g in Z.columns]].mean(axis=1) for ct, gs in markers.items()})
def g(r, k): return r[k] if k in r.index and not np.isnan(r[k]) else 0

# ---- label bubbles (rule-based, checked by hand on ambiguous bubbles)
rows = []
for (s, b), r in E.iterrows():
    sr = S.loc[(s, b)]; q = Q.loc[(s, b)]
    nonneu = sr.drop(["neurons", "t cells", "b cells"]).sort_values(ascending=False)
    best, bs, sec = nonneu.index[0], nonneu.iloc[0], nonneu.iloc[1]
    neu = g(r, "SYT1") >= 0.8
    glia_amb = max(g(r, "PLP1"), g(r, "MBP")) >= 1.0 or g(r, "GFAP") >= 1.0
    flag = []
    if bs >= 1.0 and not (neu and bs < 2):
        ct = best
        if sec > 0.5 * bs and sec > 1.0: ct = "unknown"; flag.append("mixed")
    elif neu and not glia_amb: ct = "neurons"
    elif neu and glia_amb: ct = "unknown"; flag.append("mixed_neuron_glia")
    else: ct = "unknown"; flag.append("no_clear_markers")
    if best in ("endothelial cells", "stromal cells") and bs >= 1 and sec > 0.5 * bs and sec > 1: ct = "unknown"; flag = ["mixed_vascular"]
    if ct == "astrocytes" and max(g(r, "PLP1"), g(r, "MBP")) >= 1.0:
        if bs >= 2: flag.append("ambient_oligo_RNA")
        else: ct = "unknown"; flag = ["mixed_glia"]
    if q.tc < 700: flag.append("low_counts")
    if q.mt >= 5: flag.append("high_mt")
    rows.append(dict(sample=s, tissue=TISSUE, bubble=b, cell_type=ct, n_cells=int(q.n), flag=";".join(flag),
                     mean_total_counts=int(q.tc), mean_pct_mt=round(q.mt, 1),
                     markers_used=",".join(markers[ct]) if ct in markers else ""))
L = pd.DataFrame(rows); L.to_csv(f"{OUT}/celltype_labels.csv", index=False)
print(L.cell_type.value_counts().to_dict(), "flagged:", (L.flag != "").sum())

# ---- pseudobulk
pb, ncell, dropped = {}, {}, []
for (s, ct), d in L[L.cell_type != "unknown"].groupby(["sample", "cell_type"]):
    n = d.n_cells.sum()
    if n < 20: dropped.append((s, ct, n)); continue
    pb[(s, ct)] = sum(bub_counts[(s, b)] for b in d.bubble); ncell[(s, ct)] = n
print("dropped <20 cells:", dropped)

tag = lambda c: re.sub(r"[^a-z0-9]+", "_", c.lower()).strip("_")
de, cpm = {}, {}
for ct in sorted({c for _, c in pb}):
    sm = [s for (s, c) in pb if c == ct]
    ng = md.loc[sm, "age_group"].value_counts()
    if ng.get("young", 0) < 2 or ng.get("old", 0) < 2:
        print("skip", ct, ng.to_dict()); continue
    cnt = pd.DataFrame({s: pb[(s, ct)] for s in sm}).T.fillna(0)
    cnt = cnt.loc[:, cnt.sum() >= 10].round().astype(int)
    meta_ = pd.DataFrame({"age_group": md.loc[sm, "age_group"]}, index=sm)
    dds = DeseqDataSet(counts=cnt, metadata=meta_, design="~age_group", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True); st.summary()
    r = st.results_df.copy(); r["symbol"] = r.index.map(id2sym)
    r["n_young"] = int((meta_.age_group == "young").sum()); r["n_old"] = int((meta_.age_group == "old").sum())
    r.to_csv(f"{OUT}/de_{TISSUE}_{tag(ct)}.csv"); de[ct] = r
    tot = pd.DataFrame({s: pb[(s, ct)] for s in sm}).T.fillna(0)
    cpm[ct] = tot.div(tot.sum(1), axis=0) * 1e6
    # healthy-only model NOT fitted: only 1 healthy young donor (< 2 per group)
    print(ct, r.n_young.iloc[0], r.n_old.iloc[0], "padj<.05:", (r.padj < .05).sum())

# ---- categories and caveats
cat_rules = [
 ("senescence", ["CDKN1A","CDKN2A","CDKN2B","CDKN1B","TP53","GDF15","SERPINE1","LMNB1","MDM2","GADD45A","GADD45B","TP53BP1","RB1","PLAU","IGFBP3","IGFBP7"]),
 ("inflammation/SASP", ["IL6","CXCL8","IL1B","IL1A","IL18","B2M","HLA-*","CCL*","CXCL*","TNF*","NFKB*","IL[0-9]*","C3","C1Q*","C4A","C4B","STAT1","STAT3","IFI*","ISG15","IFIT*","IRF*","TGFB*","MMP*","SERPINA3","CD74","CD14","TLR*","NLRP*","LGALS3","LYZ","S100A8","S100A9","TREM2","ICAM1","VCAM1","CSF1","CSF1R","PTGS2","OSM","LIF","F13A1","MIF","TYROBP","FCER1G","CX3CR1"]),
 ("stress/dysfunction", ["FOS","FOSB","JUN","JUNB","JUND","EGR1","ATF3","DDIT3","DDIT4","HMOX1","SOD1","SOD2","MT1*","MT2A","MT3","BAG3","HSPB1","HSPA1A","HSPA1B","NR4A1","NR4A2","IER*","GPX*","CAT","NQO1","TXNIP","CRYAB","HIF1A","BNIP3","ERN1","XBP1","ATF4","ATF6","APOE","APOD","CLU","SERPINH1","GFAP","VIM","TNFRSF*","CASP*","BCL2*","BAX","PMAIP1"]),
 ("metabolism/OXPHOS", ["MT-*","NDUF*","COX*","ATP5*","UQCR*","SDH*","CYCS","ACO2","PKM","LDHA","LDHB","GAPDH","ENO1","ENO2","ENO3","PGK1","TPI1","ALDOA","ALDOC","FASN","SCD","ACLY","HK1","HK2","PFKP","PFKM","CS","IDH*","MDH*","FABP*","CPT1*","ACAD*","SLC25*","PDHA1","PDHB","DLAT","DLD","GPI","PGAM1","FH","OGDH","SUCLA2","HADH*","ACSL*","ACAT*","PPARGC1A","SIRT*","ELOVL*","LPL","ACSS*","GLUL","SLC2A*","PRKAA*","CKB","CKMT*","AK[1-9]","GLS","GOT*","TKT","PYGB","PYGL","UQCC*","CYC1","TXN2","PRDX3"]),
 ("proteostasis", ["HSP90*","HSPA*","HSPD1","HSPE1","HSPH1","DNAJ*","CCT*","TCP1","PSM*","UBB","UBC","UBA*","UBE*","UBQLN*","UCHL1","USP*","ATG*","SQSTM1","LAMP*","CTSB","CTSD","CTSL","CTSZ","GABARAP*","MAP1LC3*","BECN1","VCP","STUB1","CHORDC1","PPIA","PPIB","P4HB","PDIA*","CALR","CANX","HYOU1","SEL1L","SYVN1","NEDD4*","CUL*","BAG*","PINK1","PRKN","TFEB","MTOR","HERPUD1"]),
]
def categorize(sym):
    if re.search(r"P\d+$", sym) and re.match(r"^(RP[LS]|EEF|EIF)", sym): return "other"
    for c, pats in cat_rules:
        if any(fnmatch.fnmatchcase(sym, p) for p in pats): return c
    return "other"
gm = pd.read_csv("data/broad/gene_map.tsv", sep="\t"); id2chrom = dict(zip(gm.gene_id, gm.chrom))
conf_17 = {"ARL17A","ARL17B","KANSL1","KANSL1-AS1","LRRC37A","LRRC37A2","LRRC37A3","MAPT","MAPT-AS1","STH","CRHR1","SPPL2C","NSF","WNT3","LINC02210","LINC02210-CRHR1","AC103810.1","AC126544.1","ARHGAP27","PLEKHM1","DBF4B","NSFP1","LRRC37A4P","AC091132.1","CRHR1-IT1","C17orf69"}
def caveat(sym, cid):
    out = []
    if id2chrom.get(cid) == "Y" or sym in ("XIST", "TSIX", "JPX"): out.append("sex-linked: young donors all female, old 2/4 male")
    if sym in conf_17: out.append("17q21.31 locus: possible genotype (inversion) effect")
    return "; ".join(out)

# ---- candidate genes and donor-level checks
rows = []
for ct, r in de.items():
    x = r[(r.pvalue < 0.05) & (r.log2FoldChange.abs() >= 0.5) & (r.baseMean >= 10)]
    for cid, xr in x.iterrows():
        d = np.log2(cpm[ct][cid] + 1); s_ = d.index; a_ = md.loc[s_, "age"].astype(float)
        rho = spearmanr(a_, d)[0] if d.nunique() > 1 else np.nan
        sg = np.sign(xr.log2FoldChange); ok = True
        for drop in s_:
            ss = [z for z in s_ if z != drop]; g_ = md.loc[ss, "age_group"]
            if (g_ == "young").sum() < 1 or (g_ == "old").sum() < 1: continue
            if np.sign(d[ss][g_ == "old"].mean() - d[ss][g_ == "young"].mean()) != sg: ok = False
        h = [z for z in s_ if md.loc[z, "healthy"]]; gh = md.loc[h, "age_group"]; hd = np.nan
        if (gh == "young").sum() >= 1 and (gh == "old").sum() >= 1: hd = d[h][gh == "old"].mean() - d[h][gh == "young"].mean()
        rows.append(dict(gene_id=cid, symbol=xr.symbol, cell_type=ct, log2FoldChange=xr.log2FoldChange, pvalue=xr.pvalue, padj=xr.padj,
                         direction="up" if xr.log2FoldChange > 0 else "down", spearman_age=rho, loo_same_direction=ok, healthy_log2diff=hd))
M = pd.DataFrame(rows)
M["healthy_same_direction"] = np.sign(M.healthy_log2diff) == np.sign(M.log2FoldChange)
M["sign_ok"] = np.sign(M.spearman_age) == np.sign(M.log2FoldChange)
agg = M.groupby(["gene_id", "symbol", "direction"]).apply(lambda d: pd.Series(dict(
    cell_types="; ".join(d.cell_type), n_cell_types=d.cell_type.nunique(), mean_log2FC=d.log2FoldChange.mean(),
    min_pvalue=d.pvalue.min(), min_padj=d.padj.min(), padj_lt_0_1_in="; ".join(d[d.padj < 0.1].cell_type),
    continuous_age_consistent=bool(d.sign_ok.all()), spearman_age_mean=d.spearman_age.mean(),
    leave_one_donor_out_consistent=bool(d.loo_same_direction.all()),
    holds_healthy_donors_direction=bool(d.healthy_same_direction.all()),
    holds_healthy_donors_direction_in="; ".join(d[d.healthy_same_direction].cell_type)))).reset_index()
agg["category"] = agg.symbol.map(categorize)
agg["caveat"] = [caveat(s, i) for s, i in zip(agg.symbol, agg.gene_id)]
agg["tissue"] = TISSUE
sel = agg[(agg.min_padj < 0.1) | (agg.n_cell_types >= 2) | (agg.category != "other")].copy()
sel["n_ct_healthy"] = sel.holds_healthy_donors_direction_in.map(lambda x: len([y for y in x.split("; ") if y]))
sel["robust_shared"] = (sel.n_cell_types >= 2) & sel.continuous_age_consistent & sel.leave_one_donor_out_consistent & (sel.n_ct_healthy >= 2) & (sel.caveat == "")
sel["padj_tier"] = np.where(sel.min_padj < 0.05, "padj<0.05", np.where(sel.min_padj < 0.1, "padj<0.1", "nominal only (p<0.05, |log2FC|>=0.5)"))
sel["list"] = sel.direction; sel["healthy_only_de"] = "not testable (1 young healthy donor)"
sel = sel.sort_values(["direction", "robust_shared", "n_cell_types", "min_pvalue"], ascending=[True, False, False, True])
cols = ["tissue","list","symbol","gene_id","category","cell_types","n_cell_types","mean_log2FC","min_pvalue","min_padj","padj_tier","padj_lt_0_1_in","continuous_age_consistent","spearman_age_mean","leave_one_donor_out_consistent","holds_healthy_donors_direction","holds_healthy_donors_direction_in","healthy_only_de","robust_shared","caveat"]
sel[cols].to_csv(f"{OUT}/age_markers.csv", index=False)
print(sel.groupby(["list", "category"]).size())

# ---- top genes (no caveat genes) -> donor CPM table
caveat_ids = {i for i in id2sym if caveat(id2sym[i], i)}
rows = []
for ct, r in de.items():
    x = r[(r.baseMean >= 10) & ~r.index.isin(caveat_ids) & r.padj.notna()].sort_values("pvalue").head(6)
    for cid in x.index:
        for s in cpm[ct].index:
            rows.append(dict(sample=s, tissue=TISSUE, cell_type=ct, gene=id2sym[cid], value=cpm[ct].loc[s, cid]))
V = pd.DataFrame(rows); V.to_csv(f"{OUT}/donor_cpm_top_genes.csv", index=False)

# ---- write cell_type into processed data
lab = {(r["sample"], r.bubble): r.cell_type for _, r in L.iterrows()}
for s in meta:
    p = f"output/processed_h5ad/{s}_processed.h5ad"; a = sc.read_h5ad(p)
    a.obs["cell_type"] = pd.Categorical([lab[(s, str(b))] for b in a.obs["leiden"]])
    a.write_h5ad(p); del a; gc.collect()

# ---- figures
donors = rf.load_donors(tissue=TISSUE, age_groups=rf.read_age_groups(BT))
rf.fig_celltype_composition(L, donors, f"{OUT}/fig3_celltype_composition_{TISSUE}.png")
for ct in de:
    t = tag(ct); d = pd.read_csv(f"{OUT}/de_{TISSUE}_{t}.csv", index_col=0)
    rf.fig_volcano(d, f"{TISSUE} {ct}", f"{OUT}/fig4_volcano_{TISSUE}_{t}.png")
    rf.fig_genes_by_age(V[V.cell_type == ct], donors, f"{TISSUE} {ct}", f"{OUT}/fig5_genes_{TISSUE}_{t}.png")
# decision log was written separately (de_markers_decision_log.md)
