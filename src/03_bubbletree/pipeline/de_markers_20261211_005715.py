#ST
# Agent-generated final script for stage 'de_markers', run 20261211_005715.
# Results: analysis_results/de_markers_20261211_005715
# Run from the project root: python src/03_bubbletree/pipeline/de_markers_20261211_005715.py

# DE markers stage: label bubbles, pseudobulk, PyDESeq2 young vs old per tissue x cell type, marker lists, figures.
import sys, os, re, json, gc, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "src"); sys.path.insert(0, "."); sys.path.insert(0, "src/01_preprocess"); sys.path.insert(0, "src/03_bubbletree"); sys.path.insert(0, "src/08_report")
import numpy as np, pandas as pd, scipy.sparse as sp, scanpy as sc
from scipy.stats import spearmanr
import bubbletree as bt
import figures as rf
from gene_map import add_gene_info
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

OUT = "analysis_results/de_markers_20261211_005715"; os.makedirs(OUT, exist_ok=True)
TREE_DIR = "analysis/bubbletree_20261211_005548"
BT_RES = "analysis_results/bubbletree_20261211_005533"
TISSUES = ["brain", "heart"]; MIN = 20
trees = bt.load_trees(TREE_DIR); print("run_dir", TREE_DIR, len(trees), "trees")

meta = pd.DataFrame(json.load(open("data/broad/metadata.json"))); meta["name"] = "Sample_" + meta.sample_id.astype(str)
M = meta.set_index("name"); M["age"] = M.age.astype(float)
M["age_group"] = pd.read_csv(f"{BT_RES}/age_groups.csv").set_index("sample").age_group
M["healthy"] = M.disease_status.isin(["normal", "healthy"])
M = M[M.tissue.isin(TISSUES)]
print(M.groupby(["tissue", "age_group", "healthy"]).size())

markers = {
 "heart": {"cardiomyocytes": ["TNNT2","MYH7","MYH6","ACTC1","MYL7","TTN","RYR2"],
  "fibroblasts": ["DCN","LUM","COL1A1","COL1A2","FBLN1"],
  "endocardial cells": ["NPR3","PCDH15","SMOC1"],
  "endothelial cells": ["PECAM1","VWF","CDH5","FLT1","EMCN"],
  "pericytes": ["RGS5","KCNJ8","PDGFRB","ABCC9"],
  "smooth muscle cells": ["MYH11","ACTA2","TAGLN","CNN1"],
  "macrophages": ["CD68","CD163","C1QA","MRC1","F13A1"],
  "monocytes": ["S100A8","S100A9","FCN1","VCAN"],
  "t cells": ["CD3E","CD2","CD3D","IL7R"],
  "nk cells": ["NKG7","GNLY","KLRD1"],
  "b cells": ["MS4A1","CD79A","CD79B"],
  "mast cells": ["KIT","TPSAB1","CPA3"],
  "adipocytes": ["ADIPOQ","PLIN1","CIDEA"],
  "neurons": ["NRXN1","PLP1","S100B","NRXN3"],
  "lymphatic cells": ["PROX1","LYVE1","CCL21","MMRN1"]},
 "brain": {"astrocytes": ["GFAP","AQP4","SLC1A2","SLC1A3","GJA1"],
  "oligodendrocytes": ["MBP","PLP1","MOBP","MOG","CNP"],
  "oligodendrocyte progenitor cells": ["PDGFRA","CSPG4","VCAN","OLIG1","OLIG2"],
  "neurons": ["SNAP25","RBFOX3","SLC17A7","GAD1","GAD2","SYT1"],
  "phagocytes": ["CSF1R","P2RY12","C3","CD74","CD14","APBB1IP"],
  "endothelial cells": ["CLDN5","FLT1","VWF","PECAM1"],
  "stromal cells": ["PDGFRB","DCN","COL1A2","COL1A1","LUM"],
  "t cells": ["CD3E","CD2","SKAP1","IL7R"],
  "b cells": ["MS4A1","CD79A","CD79B"]}}
cmg = ["TNNT2","MYH7","MYH6","ACTC1","TTN","RYR2","MYL7"]
allg = {t: sorted({g for v in m.values() for g in v} | set(cmg)) for t, m in markers.items()}

# ---- pass 1: per-bubble marker stats
stats = {}
for s, r in M.iterrows():
    f = f"output/processed_h5ad/{s}_processed.h5ad"
    if not os.path.exists(f): print("MISSING", s); continue
    a = sc.read_h5ad(f); add_gene_info(a)
    sym = a.var.symbol.values; want = set(allg[r.tissue])
    idx = [i for i, g in enumerate(sym) if g in want]
    X = a.X[:, idx]; X = X.toarray() if sp.issparse(X) else X
    d = pd.DataFrame(X, columns=sym[idx]); d = d.loc[:, ~d.columns.duplicated()]
    d["bubble"] = a.obs.leiden.astype(str).values
    mean = d.groupby("bubble").mean(); frac = (d.drop(columns="bubble") > 0).groupby(d.bubble).mean()
    qc = a.obs.groupby(a.obs.leiden.astype(str)).agg(n_cells=("total_counts","size"), tc=("total_counts","mean"), mt=("pct_counts_is_mt","mean"))
    stats[s] = (mean, frac, qc); del a; gc.collect()

def lab_bubble(t, b, mean, frac, qc):
    n = int(qc.loc[b, "n_cells"]); tc = qc.loc[b, "tc"]; mt = qc.loc[b, "mt"]
    sc_ = {}; avail = {}
    for ct, gl in markers[t].items():
        g = [x for x in gl if x in frac.columns]; avail[ct] = g
        sc_[ct] = frac.loc[b, g].mean() if len(g) >= 2 else 0.0
    note = []
    if t == "heart":
        g = [x for x in cmg if x in mean.columns]; cmm = mean.loc[b, g].mean()
        ecs = sc_["endocardial cells"]
        cand = {k: v for k, v in sc_.items() if k not in ("cardiomyocytes", "endocardial cells")}
        if cmm >= 2.0 and sc_["adipocytes"] < 0.5:
            return "cardiomyocytes", cmm, avail["cardiomyocytes"], "" if n >= 20 else "small_bubble", n, tc, mt
        if ecs >= 0.4 and sc_["endothelial cells"] >= 0.45: cand = {"endocardial cells": ecs}
        top = sorted(cand.items(), key=lambda x: -x[1]); thr = 0.05
    else:
        top = sorted(sc_.items(), key=lambda x: -x[1]); thr = 0.10
    ct, f1 = top[0]; f2 = top[1][1] if len(top) > 1 else 0
    if f1 < 0.30: ct = "unknown"; note.append("no_clear_markers")
    elif f1 - f2 < thr: note.append(f"ambiguous_with_{top[1][0]}"); ct = "unknown"
    if n < 20: note.append("small_bubble")
    if mt >= 3: note.append("high_mito")
    if ct == "unknown" and tc < 1500: note.append("low_counts")
    return ct, f1, avail.get(ct, []), ";".join(note), n, tc, mt

labs = []
for s, (mean, frac, qc) in stats.items():
    t = M.loc[s, "tissue"]
    for b in frac.index:
        ct, f1, mk, flag, n, tc, mt = lab_bubble(t, b, mean, frac, qc)
        labs.append(dict(sample=s, tissue=t, bubble=b, cell_type=ct, n_cells=n, markers=",".join(mk), marker_score=round(float(f1), 3),
                         mean_counts=round(float(tc)), pct_mt=round(float(mt), 2), flag=flag))
L = pd.DataFrame(labs); L.to_csv(f"{OUT}/celltype_labels.csv", index=False)
print(L.groupby("tissue").apply(lambda x: pd.Series({"bubbles": len(x), "unknown": (x.cell_type == "unknown").sum(), "flagged": (x.flag != "").sum()})))
lab_map = {(r["sample"], r.bubble): r.cell_type for _, r in L.iterrows()}

# ---- pass 2: pseudobulk, write obs['cell_type'] back
bub_sums = {}; ncell = {}; symmap = {}
for s in stats:
    f = f"output/processed_h5ad/{s}_processed.h5ad"
    a = sc.read_h5ad(f); add_gene_info(a)
    a.obs["cell_type"] = pd.Categorical([lab_map[(s, str(b))] for b in a.obs.leiden])
    symmap.update(dict(zip(a.var_names, a.var.symbol.astype(str))))
    C = a.layers["counts"]; cols = {}; nn = {}
    for ct in a.obs.cell_type.cat.categories:
        m = (a.obs.cell_type == ct).values
        cols[ct] = np.asarray(C[m].sum(axis=0)).ravel(); nn[ct] = int(m.sum())
    bub_sums[s] = pd.DataFrame(cols, index=a.var_names); ncell[s] = nn
    a.write_h5ad(f, compression="gzip"); del a, C; gc.collect()

inter = {t: sorted(set.intersection(*[set(bub_sums[s].index) for s in bub_sums if M.loc[s, "tissue"] == t])) for t in TISSUES}
def tag(x): return re.sub(r"[^a-z0-9]+", "_", x.lower()).strip("_")

def run_de(t, ct, sub):
    counts = pd.DataFrame({s: bub_sums[s].loc[inter[t], ct] for s in sub}).T.astype(int)
    counts = counts.loc[:, counts.sum() >= 10]
    meta_ = pd.DataFrame({"age_group": [M.loc[s, "age_group"] for s in sub]}, index=sub)
    dds = DeseqDataSet(counts=counts, metadata=meta_, design="~age_group", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["age_group", "old", "young"], quiet=True); st.summary()
    r = st.results_df.copy(); r["symbol"] = [symmap.get(g, g) for g in r.index]
    r["n_young"] = int((meta_.age_group == "young").sum()); r["n_old"] = int((meta_.age_group == "old").sum())
    return r

de = {}; skipped = []
for t in TISSUES:
    ss = [s for s in bub_sums if M.loc[s, "tissue"] == t]
    for ct in sorted({c for s in ss for c in ncell[s] if c != "unknown"}):
        ok = [s for s in ss if ncell[s].get(ct, 0) >= MIN]
        for sub, name in [(ok, "all"), ([s for s in ok if M.loc[s, "healthy"]], "healthy")]:
            y = sum(M.loc[s, "age_group"] == "young" for s in sub); o = sum(M.loc[s, "age_group"] == "old" for s in sub)
            if y < 2 or o < 2: skipped.append((t, ct, name, y, o)); continue
            r = run_de(t, ct, sub); de[(t, ct, name)] = r
            r.to_csv(f"{OUT}/de_{t}_{tag(ct)}" + ("_healthy" if name == "healthy" else "") + ".csv")
print("skipped", skipped)

# ---- donor CPM
def cpm(s, ct): v = bub_sums[s][ct]; return v / v.sum() * 1e6
CPM = {}
for (t, ct, name) in de:
    if name == "all":
        ok = [s for s in bub_sums if M.loc[s, "tissue"] == t and ncell[s].get(ct, 0) >= MIN]
        CPM[(t, ct)] = pd.DataFrame({s: cpm(s, ct) for s in ok}).T

# ---- categories
def cat_of(sym):
    g = sym.upper()
    if g in {"CDKN1A","CDKN2A","CDKN2B","CDKN1B","TP53","MDM2","GLB1","LMNB1","SERPINE1","GDF15","TP53INP1","PLAU","IGFBP3","IGFBP7","IGFBP5","IGFBP4","CCND1","RB1","SIRT1","ZMAT3","BTG1","BTG2"}: return "senescence"
    if re.match(r"^(HLA-|IL\d|CXCL|CCL\d|CX3C|TNF|NFKB|IFI|IFIT|ISG|OAS|MX1|STAT1|IRF|TLR|NLR|C1Q|C1R|C1S|C3$|C4|SAA|LCN2|ICAM|VCAM|S100A8|S100A9|S100A12|PTGS2|MMP\d|TIMP1|CD74|B2M|TAP1|PSMB9|PSMB8|CSF|LIF|OSM|IL6|CXCR|CCR|LGALS3|TGFB|CFB|CFH|SERPING1|GBP|NLRP|AIM2|CD14|FCGR|LYZ|HMGB)", g): return "inflammation/SASP"
    if g.startswith("MT-") or re.match(r"^(NDUF|COX\d|COX[4-8]|ATP5|ATP6V|UQCR|SDH[A-D]|CYC1|CYCS|PPARG|PPARA|PGC|ACADM|ACADV|ACADL|ACAT|CPT1|CPT2|HADH|ETFA|ETFB|IDH[23]|CS$|MDH2|OGDH|DLD|DLAT|PDHA|PDHB|FH$|SUCL|ACO2|PRKAA|SLC25A|HK[12]$|PFKM|PFKP|PKM|ENO[123]|GAPDH|LDHA|LDHB|ALDO|TPI1|PGK1|FABP|CKMT|CKM|CKB|COQ|TXN2|PRDX3|SOD2|ECHS1|HSD17B10|GLUD1|MPC|TFAM|NRF1|ACLY|FASN|SCD|ACSL|ACACB|PLIN|PNPLA|LPL|CD36|DGAT)", g): return "metabolism/OXPHOS"
    if re.match(r"^(HSP|DNAJ|HSPA|HSPB|HSPD|HSPE|CRYAB|BAG\d|PSM[ABCD]|UB[BCA2E]|UBE2|UBA|USP\d|SQSTM1|ATG\d|MAP1LC3|GABARAP|BECN|LAMP|CTS[BDLZ]|VCP|CHORD|STIP1|FKBP|PPID|CCT\d|TCP1|PDI|P4HB|CALR|CANX|HYOU1|SEL1L|DDIT4|TRIM\d|PINK1|PARK|SESN|ULK|TFEB|MTOR|SERPINH1|ST13|CLU$|AHSA|PFDN|TXNDC|SGTA|HSF)", g): return "proteostasis"
    if re.match(r"^(FOS|JUN|ATF|DDIT3|GADD45|NR4A|EGR|IER|KLF[246]|HIF1A|MT\d|MT1|MT2|NFE2L2|HMOX|NQO1|GPX|SOD1|CAT$|TXNIP|BAX|BCL2|CASP|BAD$|BNIP|DUSP|SOCS|HSPB|FKBP5|ANKRD1|NPPA|NPPB|MYH7$|XIRP|COL1A|COL3A|COL5|COL6|FN1|POSTN|TGFB|CTGF|CCN[12]|LOX|SPP1|THBS|ACTA2|VIM|CCL2|CD44|ADAMTS|FBN|SERPINE|APOE|APP|SNCA|MAPT|GFAP|OXR1|BCL6|TXNRD|PRDX\d)", g): return "stress/dysfunction"
    return "other"
OTHER_FIX = {"C4orf46","IL1RAPL2","HSPG2","USP54","UBE2QL1","USP9Y","ANKRD13A","ANKRD19P","BCL2L2-PABPN1","ADAMTS15","ADAMTS19","FBN2","XIRP2","IFITM10"}
def cat2(sym): return "other" if sym in OTHER_FIX else cat_of(sym)
YLINK = {"USP9Y","DDX3Y","UTY","KDM5D","RPS4Y1","RPS4Y2","EIF1AY","ZFY","TXLNGY","NLGN4Y","PRKY","TMSB4Y","XIST","LINC00278","TTTY14","KDM6A","EIF2S3","DDX3X"}

def metrics(t, ct, g):
    X = CPM[(t, ct)]; v = np.log2(X[g] + 1)
    ages = np.array([M.loc[s, "age"] for s in X.index]); grp = np.array([M.loc[s, "age_group"] for s in X.index])
    rho, p = spearmanr(ages, v); d = v[grp == "old"].mean() - v[grp == "young"].mean(); ok = True
    for i in range(len(v)):
        m = np.ones(len(v), bool); m[i] = False
        dd = v[m & (grp == "old")].mean() - v[m & (grp == "young")].mean()
        if np.sign(dd) != np.sign(d): ok = False
    return rho, p, ok

def disease_check(t, ct, ens, direction):
    X = CPM[(t, ct)]; v = np.log2(X[ens] + 1)
    grp = np.array([M.loc[s, "age_group"] for s in X.index]); dis = np.array([M.loc[s, "disease_status"] for s in X.index])
    sgn = 1 if direction == "up" else -1; ok = True
    for d in set(dis):
        if d in ("normal", "healthy"): continue
        m = dis != d
        if (m & (grp == "young")).sum() < 1 or (m & (grp == "old")).sum() < 1: continue
        dd = v[m & (grp == "old")].mean() - v[m & (grp == "young")].mean()
        if np.sign(dd) != sgn: ok = False
    return ok

rows = []
for (t, ct, name), r in de.items():
    if name != "all": continue
    rh = de.get((t, ct, "healthy"))
    sel = r[(r.padj < 0.05) | ((r.pvalue < 0.01) & (r.log2FoldChange.abs() >= 0.5))]
    for g, x in sel.iterrows():
        rho, p, loo = metrics(t, ct, g); hl = hp = hq = np.nan
        if rh is not None and g in rh.index: hl, hp, hq = rh.loc[g, ["log2FoldChange", "pvalue", "padj"]]
        rows.append(dict(tissue=t, cell_type=ct, ensembl=g, gene=x.symbol, direction="up" if x.log2FoldChange > 0 else "down", log2FC=x.log2FoldChange,
            pvalue=x.pvalue, padj=x.padj, baseMean=x.baseMean, healthy_log2FC=hl, healthy_pvalue=hp, healthy_padj=hq,
            spearman_rho_age=rho, spearman_p=p, loo_consistent=loo, n_young=x.n_young, n_old=x.n_old))
H = pd.DataFrame(rows)
rows = []
for (t, ct, name), rh in de.items():   # hits driven by the healthy-only model
    if name != "healthy": continue
    r = de[(t, ct, "all")]; have = set(H[(H.tissue == t) & (H.cell_type == ct)].ensembl)
    for g, x in rh[rh.padj < 0.05].iterrows():
        if g in have or g not in r.index: continue
        ra = r.loc[g]
        if ra.pvalue < 0.05 and np.sign(ra.log2FoldChange) == np.sign(x.log2FoldChange):
            rho, p, loo = metrics(t, ct, g)
            rows.append(dict(tissue=t, cell_type=ct, ensembl=g, gene=ra.symbol, direction="up" if ra.log2FoldChange > 0 else "down", log2FC=ra.log2FoldChange,
                pvalue=ra.pvalue, padj=ra.padj, baseMean=ra.baseMean, healthy_log2FC=x.log2FoldChange, healthy_pvalue=x.pvalue, healthy_padj=x.padj,
                spearman_rho_age=rho, spearman_p=p, loo_consistent=loo, n_young=ra.n_young, n_old=ra.n_old))
H = pd.concat([H, pd.DataFrame(rows)], ignore_index=True)
H["category"] = H.gene.map(cat2)
sg = np.where(H.direction == "up", 1, -1)
H["healthy_supported"] = (np.sign(H.healthy_log2FC) == sg) & (H.healthy_pvalue < 0.05)
H["cont_supported"] = (np.sign(H.spearman_rho_age) == sg) & (H.spearman_p < 0.05)
H["sex_linked"] = H.gene.isin(YLINK); H["strong"] = (H.padj < 0.05) | (H.healthy_padj < 0.05)
H.to_csv(f"{OUT}/age_markers_per_celltype.csv", index=False)

agg = []
for (t, g, d), x in H.groupby(["tissue", "gene", "direction"]):
    tested_h = [ct for ct in x.cell_type if (t, ct, "healthy") in de]
    agg.append(dict(tissue=t, gene=g, ensembl=x.ensembl.iloc[0], direction=d, category=x.category.iloc[0], n_cell_types=x.cell_type.nunique(),
        cell_types=";".join(sorted(x.cell_type)), median_log2FC=x.log2FC.median(), best_padj=x.padj.min(), best_pvalue=x.pvalue.min(),
        best_healthy_padj=x.healthy_padj.min(), holds_healthy=bool(x.healthy_supported.any()), healthy_cell_types=";".join(sorted(x[x.healthy_supported].cell_type)),
        healthy_testable=len(tested_h) > 0, continuous_age_supported=bool(x.cont_supported.any()), cont_cell_types=";".join(sorted(x[x.cont_supported].cell_type)),
        single_donor_driven=bool((~x.loo_consistent).any()), sex_linked=bool(x.sex_linked.any()), significant_padj05=bool(x.strong.any())))
A = pd.DataFrame(agg); A["multi_cell_type"] = A.n_cell_types >= 2
A["robust"] = A.multi_cell_type & A.holds_healthy & A.continuous_age_supported & ~A.sex_linked & ~A.single_donor_driven & (A.best_padj < 0.25)
A["disease_group_consistent"] = [np.nan if not r.robust else all(disease_check(r.tissue, ct, r.ensembl, r.direction) for ct in r.cell_types.split(";")) for _, r in A.iterrows()]
A["listed_reason"] = np.where(A.significant_padj05, "padj<0.05", np.where(A.multi_cell_type, "shared_nominal", np.where(A.category != "other", "functional_category", "")))
A["healthy_testable_note"] = np.where(A.tissue == "brain", "brain: only 1 healthy young donor, healthy-only model not possible; young group is 2/3 MS (disease confounded)", "")
Al = A[A.listed_reason != ""].sort_values(["tissue", "direction", "robust", "n_cell_types", "best_pvalue"], ascending=[True, True, False, False, True])
cols = ["tissue","direction","gene","ensembl","category","cell_types","n_cell_types","median_log2FC","best_pvalue","best_padj","best_healthy_padj","listed_reason","holds_healthy",
        "healthy_cell_types","healthy_testable","continuous_age_supported","cont_cell_types","single_donor_driven","sex_linked","disease_group_consistent","robust","healthy_testable_note"]
Al = Al[cols]; assert Al.category.notna().all() and (Al.category != "").all()
Al.to_csv(f"{OUT}/age_markers.csv", index=False)

# ---- top genes per cell type, donor CPM
vals = []
for (t, ct, name), r in de.items():
    if name != "all": continue
    rr = r[(r.baseMean >= 10) & (~r.symbol.str.startswith("ENSG"))].dropna(subset=["pvalue"]).sort_values("pvalue")
    top = rr[~rr.symbol.duplicated()].head(6); X = CPM[(t, ct)]
    for ens, x in top.iterrows():
        for s in X.index: vals.append(dict(sample=s, tissue=t, cell_type=ct, gene=x.symbol, value=float(X.loc[s, ens])))
V = pd.DataFrame(vals); V.to_csv(f"{OUT}/donor_cpm_top_genes.csv", index=False)

# ---- report figures
agt = rf.read_age_groups(BT_RES)
for t in TISSUES:
    donors = rf.load_donors(tissue=t, age_groups=agt)
    rf.fig_celltype_composition(L[L.tissue == t], donors, f"{OUT}/fig3_celltype_composition_{t}.png")
    for (tt, ct, name), r in de.items():
        if tt != t or name != "all": continue
        rf.fig_volcano(r, f"{t} {ct}", f"{OUT}/fig4_volcano_{t}_{tag(ct)}.png")
        rf.fig_genes_by_age(V[(V.tissue == t) & (V.cell_type == ct)], donors, f"{t} {ct}", f"{OUT}/fig5_genes_{t}_{tag(ct)}.png")
print("done")
