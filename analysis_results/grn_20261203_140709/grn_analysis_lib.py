
import os, json, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = "analysis_results/grn_20261203_140709"
DE = "analysis_results/de_markers_20261203_112951"
TAGS = {"cardiomyocytes":"cardiomyocytes","fibroblasts":"fibroblasts","endothelial cells":"endothelial_cells",
        "smooth muscle cells":"smooth_muscle_cells","macrophages":"macrophages","pericytes":"pericytes","endocardial cells":"endocardial_cells"}

def load_meta():
    m = pd.DataFrame(json.load(open("data/broad/metadata.json")))
    m = m[m.tissue == "heart"].copy()
    m["age"] = m.age.astype(float); m["sample"] = m.sample_id.astype(int)
    m["healthy"] = m.disease_status.eq("normal")
    m["age_group"] = np.where(m.age <= 44, "young", "old")   # same split as bubbletree: young = 9,27,39,40,44
    return m.set_index("sample")

def ct_markers(ct):
    am = pd.read_csv(f"{DE}/age_markers.csv")
    d = pd.read_csv(f"{DE}/de_heart_{TAGS[ct]}.csv")
    m = am[am.celltypes_all.apply(lambda s: ct in s.split(","))][["symbol"]].drop_duplicates()
    m = m.merge(d[["symbol","all_log2FC_old_vs_young"]].drop_duplicates("symbol"), on="symbol", how="left")
    m["direction"] = np.where(m.all_log2FC_old_vs_young > 0, "up", "down")
    return m

def donor_activity(ct, name, meta, min_targets=10, suffix=""):
    t = TAGS[ct]
    reg = pd.read_csv(f"{OUT}/regulons_{t}{suffix}.csv")
    reg = reg[reg.n_targets >= min_targets]
    auc = pd.read_parquet(f"{OUT}/aucell_{t}{suffix}.parquet")
    cells = pd.read_csv(f"{OUT}/scenic_input/{t}_cells.csv").set_index("cell")
    auc = auc[[c for c in auc.columns if c in set(reg.regulon)]]
    dm = auc.groupby(cells.loc[auc.index, "sample"].values).mean()
    dm.index.name = "sample"
    n = cells["sample"].value_counts()
    long = dm.reset_index().melt(id_vars="sample", var_name="regulon", value_name="mean_aucell")
    long["cell_type"] = ct; long["n_cells"] = long["sample"].map(n)
    return long, reg

def age_tests(act, meta):
    rows = []
    for (ct, rg), g in act.groupby(["cell_type", "regulon"]):
        g = g.merge(meta[["age","age_group","healthy","disease_status"]], left_on="sample", right_index=True)
        r = dict(cell_type=ct, regulon=rg)
        for lab, gg in [("all", g), ("healthy", g[g.healthy])]:
            y = gg[gg.age_group == "young"].mean_aucell; o = gg[gg.age_group == "old"].mean_aucell
            r[f"{lab}_n_young"] = len(y); r[f"{lab}_n_old"] = len(o)
            r[f"{lab}_diff_old_minus_young"] = o.mean() - y.mean() if len(y) and len(o) else np.nan
            if len(y) >= 2 and len(o) >= 2:
                r[f"{lab}_t_p"] = stats.ttest_ind(o, y, equal_var=False).pvalue
                r[f"{lab}_mwu_p"] = stats.mannwhitneyu(o, y).pvalue
            else:
                r[f"{lab}_t_p"] = r[f"{lab}_mwu_p"] = np.nan
            if len(gg) >= 4:
                rho, p = stats.spearmanr(gg.age, gg.mean_aucell); r[f"{lab}_spearman_rho"] = rho; r[f"{lab}_spearman_p"] = p
            else:
                r[f"{lab}_spearman_rho"] = r[f"{lab}_spearman_p"] = np.nan
        rows.append(r)
    df = pd.DataFrame(rows)
    for lab in ["all", "healthy"]:
        for k in ["t_p", "mwu_p", "spearman_p"]:
            c = f"{lab}_{k}"; df[c.replace("_p", "_fdr")] = np.nan
            for ct, idx in df.groupby("cell_type").groups.items():
                v = df.loc[idx, c]; ok = v.notna()
                if ok.sum(): df.loc[v.index[ok], c.replace("_p", "_fdr")] = multipletests(v[ok], method="fdr_bh")[1]
    return df

def overlap_tests(ct, reg, genes_in_matrix):
    mk = ct_markers(ct); mk = mk[mk.symbol.isin(genes_in_matrix)]
    up = set(mk[mk.direction == "up"].symbol); dn = set(mk[mk.direction == "down"].symbol); allm = up | dn
    N = len(genes_in_matrix); rows = []
    for _, r in reg.iterrows():
        tg = set(r.targets.split(";")); a = len(tg & allm)
        table = [[a, len(allm) - a], [len(tg) - a, N - len(allm) - len(tg) + a]]
        _, p = stats.fisher_exact(table, alternative="greater")
        rows.append(dict(cell_type=ct, regulon=r.regulon, tf=r.tf, n_targets=r.n_targets, n_up=len(tg & up), n_down=len(tg & dn),
                         n_markers=a, up_genes=";".join(sorted(tg & up)), down_genes=";".join(sorted(tg & dn)), overlap_p=p,
                         n_markers_in_matrix=len(allm), n_genes_matrix=N))
    df = pd.DataFrame(rows)
    if len(df): df["overlap_fdr"] = multipletests(df.overlap_p, method="fdr_bh")[1]
    return df
