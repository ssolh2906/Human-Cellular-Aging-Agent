#ST
# Agent-generated final script for stage 'pseudotime', run 20261209_054555.
# Results: analysis_results/pseudotime_20261209_054555
# Run from the project root: python src/05_pseudotime/pipeline/pseudotime_20261209_054555.py

# Final script for stage 'pseudotime', run 20261209_054555 (pipeline run 20261209_021453).
"""Age-anchored Palantir pseudotime for heart cell types (root = youngest included donor Sample_1939).
Builds pooled inputs, calls run_palantir.py once per cell type (subprocess.run, sys.executable), then donor tests,
genes, regulons, hub TFs. Run from the project root. Output folder: env PT_OUT (default analysis_results/pseudotime_20261209_054555)."""
import os, re, sys, json, itertools, subprocess, warnings
import numpy as np, pandas as pd, scipy.sparse as sp, anndata as an, scanpy as sc
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu, rankdata
from sklearn.neighbors import NearestNeighbors
warnings.filterwarnings("ignore")

OUT = os.environ.get("PT_OUT", "analysis_results/pseudotime_20261209_054555")
G = "analysis_results/grn_20261209_022950/"
DE = "analysis_results/de_markers_20261209_022513/"   # same folder the GRN log names
EXCL, ROOT, SEED, NHVG = "Sample_1941", "Sample_1939", 0, 2000
TAGS = {'cardiomyocytes': 'cardiomyocytes', 'endocardial_cells': 'endocardial cells', 'endothelial_cells': 'endothelial cells',
        'fibroblasts': 'fibroblasts', 'macrophages': 'macrophages', 'pericytes': 'pericytes'}
os.makedirs(OUT + "/palantir_input", exist_ok=True); os.makedirs("output", exist_ok=True)
if not os.path.exists(G + "hub_tfs.csv"): raise SystemExit("no hub_tfs.csv in GRN folder")

# ---------------- metadata, labels, eligibility ----------------
meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
heart = meta[meta.tissue == "heart"].copy(); heart['age'] = heart.age.astype(float); heart['sample'] = "Sample_" + heart.sample_id.astype(str)
inc = heart[heart['sample'] != EXCL].copy()
assert inc.sort_values('age').iloc[0]['sample'] == ROOT
inc['healthy'] = inc.disease_status.eq('normal'); inc['age_group'] = np.where(inc.age < 55, 'young', 'old')
lab = pd.read_csv(DE + "celltype_labels.csv"); lab['bubble'] = lab.bubble.astype(str)   # flags live here (no obs['cell_type_flag'])
rows = []
for s in heart['sample']:
    ad = sc.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad", backed='r')
    o = ad.obs[['cell_type', 'leiden']].copy(); o['bubble'] = o.leiden.astype(str)
    o = o.merge(lab[lab['sample'] == s][['bubble', 'flag']], on='bubble', how='left'); o['sample'] = s; rows.append(o); ad.file.close()
allobs = pd.concat(rows); allobs['flagged'] = allobs.flag.notna()
ok_obs = allobs[(allobs['sample'] != EXCL) & (~allobs.flagged) & (allobs.cell_type != 'unknown')]
elig = {}
for tag, ct in TAGS.items():
    c = ok_obs[ok_obs.cell_type == ct].groupby('sample').size(); c = c[c >= 20]
    d = inc.set_index('sample').loc[c.index]
    nh = d[d.healthy].groupby('age_group').size().reindex(['young', 'old']).fillna(0)
    ng = d.groupby('age_group').size().reindex(['young', 'old']).fillna(0)
    elig[tag] = dict(ok=bool((nh >= 2).all() and (ng >= 2).all()), cap=int(max(200, np.percentile(c.values, 25))))
RUN = [t for t, e in elig.items() if e['ok']]
print("run:", RUN, "skipped:", [t for t in TAGS if t not in RUN])

# ---------------- pool (genes common to all donors, capped per donor, counts layer from processed files) ----------------
gs = {}
for s in inc['sample']:
    a_ = sc.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad", backed='r'); gs[s] = a_.var[['symbol', 'chrom']].copy(); a_.file.close()
inter_list = sorted(set.intersection(*[set(v.index) for v in gs.values()])); varI = gs[ROOT].loc[inter_list]
pool = {t: [] for t in RUN}
for s in inc['sample']:
    ad = sc.read_h5ad(f"output/processed_h5ad/{s}_processed.h5ad"); sid = s.split('_')[1]
    m = allobs[allobs['sample'] == s].reset_index(drop=True)
    assert (m.cell_type.values == ad.obs.cell_type.values).all()
    ok = (~m.flagged.values) & (m.cell_type.values != 'unknown'); mi = inc.set_index('sample').loc[s]
    gi = ad.var_names.get_indexer(inter_list)
    for t in RUN:
        idx = np.flatnonzero(ok & (ad.obs.cell_type.values == TAGS[t]))
        if len(idx) < 20: continue
        rng = np.random.default_rng(SEED); cap = elig[t]['cap']
        if len(idx) > cap: idx = np.sort(rng.choice(idx, cap, replace=False))
        sub = ad[idx]; o = pd.DataFrame(index=[f"{sid}_{b}" for b in sub.obs['barcode']])
        o['sample'] = s; o['age'] = float(mi.age); o['sex'] = mi.sex; o['disease_status'] = mi.disease_status
        o['healthy'] = bool(mi.healthy); o['age_group'] = mi.age_group
        o['total_counts'] = sub.obs.total_counts.values; o['pct_counts_mt'] = sub.obs.pct_counts_is_mt.values; o['cell_type'] = TAGS[t]
        A = an.AnnData(sp.csr_matrix(sub.X[:, gi]).astype(np.float32), obs=o, var=pd.DataFrame(index=inter_list))
        A.layers['counts'] = sp.csr_matrix(sub.layers['counts'][:, gi]).astype(np.float32)
        pool[t].append(A)
    del ad
full = {}
for t in RUN:
    full[t] = an.concat(pool[t]); full[t].var = varI.copy()
    n = full[t].obs['sample'].value_counts(); print(t, full[t].shape, 'cap', elig[t]['cap'], 'max/min donor', round(n.max() / n.min(), 2))

am = pd.read_csv(DE + "age_markers.csv")
def markers_for(ct):
    return am[am.cell_types.fillna('').apply(lambda s: ct in s.split(';'))]

# ---------------- HVG (no age markers, no sex genes), PCA, neighbours, UMAP, donor mixing, save inputs ----------------
inp, info, mixrows = {}, {}, []
for t in RUN:
    ad = full[t].copy()
    sex = (ad.var.symbol.isin(['XIST', 'TSIX'])) | (ad.var.chrom.astype(str) == 'Y')
    ad = ad[:, ~sex.values].copy(); sc.pp.filter_genes(ad, min_cells=10)
    sc.pp.highly_variable_genes(ad, n_top_genes=NHVG, flavor='seurat')
    h = ad[:, ad.var.highly_variable].copy()
    Z = h.copy(); sc.pp.scale(Z, max_value=10); sc.tl.pca(Z, n_comps=50, random_state=0)
    vr = Z.uns['pca']['variance_ratio']; y = (vr - vr.min()) / (vr.max() - vr.min()); xn = np.arange(50) / 49
    npc = int(np.clip(int(np.argmax(np.abs(y + xn - 1) / np.sqrt(2))) + 1, 10, 30))
    h.obsm['X_pca'] = Z.obsm['X_pca'][:, :npc].copy(); h.uns['pca'] = {'variance_ratio': vr}
    mk = markers_for(TAGS[t])
    info[t] = dict(npc=npc, n_hvg=h.n_vars, n_age_markers_in_hvg=int(h.var.symbol.isin(set(mk.symbol)).sum()))
    sc.pp.neighbors(h, n_neighbors=30, use_rep='X_pca', random_state=0); sc.tl.umap(h, random_state=0)
    nn = NearestNeighbors(n_neighbors=31).fit(h.obsm['X_pca']); _, ix = nn.kneighbors(h.obsm['X_pca']); ix = ix[:, 1:]
    s = np.asarray(h.obs['sample'].astype(str).tolist(), dtype=object); same = (s[ix] == s[:, None]).mean(1); h.obs['same_donor_frac'] = same
    d = pd.DataFrame({'frac': same, 'sample': s}).groupby('sample').frac.median(); fr = h.obs['sample'].astype(str).value_counts(normalize=True)
    mixrows.append(pd.DataFrame({'cell_type': t, 'sample': d.index, 'median_same_donor_frac': d.values, 'expected_if_mixed': fr.reindex(d.index).values}))
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.5))
    for ax, c in zip(axs, ['sample', 'age', 'disease_status']): sc.pl.umap(h, color=c, ax=ax, show=False, size=6, title=f"{t}: {c}")
    plt.savefig(f"output/umap_donor_{t}.png", dpi=70, bbox_inches='tight'); plt.close()
    for c in ['sample', 'sex', 'disease_status', 'age_group', 'cell_type']: h.obs[c] = h.obs[c].astype(str).astype('category')
    h.obs['healthy'] = h.obs['healthy'].astype(bool); h.obs['age'] = h.obs['age'].astype(float)
    h.var = h.var[['symbol', 'chrom']].copy(); h.var['symbol'] = h.var.symbol.astype(str); h.var['chrom'] = h.var.chrom.astype(str); h.var.index.name = None
    h.uns = {k: v for k, v in h.uns.items() if k == 'pca'}
    h.write_h5ad(f"{OUT}/palantir_input/{t}.h5ad"); inp[t] = h
pd.concat(mixrows).to_csv(f"{OUT}/donor_mixing_knn.csv", index=False)

# ---------------- Palantir (one cell type at a time, age-anchored root) ----------------
for t in RUN:
    with open(f"{OUT}/palantir_{t}.log", "w") as lf:
        r = subprocess.run([sys.executable, "src/05_pseudotime/run_palantir.py", "--in", f"{OUT}/palantir_input/{t}.h5ad", "--name", t,
                            "--out", OUT, "--seed", "0", "--root-sample", ROOT], stdout=lf, stderr=subprocess.STDOUT)
    last = open(f"{OUT}/palantir_{t}.log").read().strip().splitlines()[-1]
    if r.returncode != 0 or not last.endswith("done"): raise SystemExit(f"Palantir failed for {t}; see {OUT}/palantir_{t}.log")

# ---------------- axis checks; add raw root-defined columns (no reversal) ----------------
PT, diag = {}, {}
for t in RUN:
    a_ = sc.read_h5ad(f"{OUT}/pseudotime_{t}.h5ad")
    a_.obs['pseudotime_age'] = a_.obs['palantir_pseudotime'].astype(float); a_.obs['dpt_pseudotime_age'] = a_.obs['dpt_pseudotime'].astype(float)
    a_.write_h5ad(f"{OUT}/pseudotime_{t}.h5ad")
    c = pd.read_csv(f"{OUT}/pseudotime_cells_{t}.csv", index_col=0); o = a_.obs.loc[c.index]
    c['age'] = o.age.values; c['healthy'] = o.healthy.values; c['disease_status'] = o.disease_status.values
    c['pseudotime_age'] = c.palantir_pseudotime; c['dpt_pseudotime_age'] = c.dpt_pseudotime; c.to_csv(f"{OUT}/pseudotime_cells_{t}.csv")
    rs = pd.read_csv(f"{OUT}/root_stability_{t}.csv"); lg = open(f"{OUT}/palantir_{t}.log").read()
    diag[t] = dict(root_cell=re.search(r"root (\S+) \(donor", lg).group(1), n_multiscale=int(re.search(r"(\d+) multiscale", lg).group(1)),
                   root_rho_min=rs.spearman_vs_main.min(), root_rho_median=rs.spearman_vs_main.median(), root_rhos=";".join(f"{x:.3f}" for x in rs.spearman_vs_main),
                   palantir_vs_dpt_rho=float(re.search(r"DPT vs Palantir: rho (-?[\d.]+)", lg).group(1)),
                   rho_total_counts=spearmanr(o.palantir_pseudotime, o.total_counts)[0], rho_pct_mt=spearmanr(o.palantir_pseudotime, o.pct_counts_mt)[0])
    PT[t] = a_
    dc = np.asarray(a_.obsm['DM_EigenVectors']); fig, axs = plt.subplots(1, 4, figsize=(20, 4.2))
    sc.pl.umap(a_, color='pseudotime_age', ax=axs[0], show=False, size=5, title=f"{t} Palantir (root=1939)")
    sc.pl.umap(a_, color='age', ax=axs[1], show=False, size=5, title='age')
    for ax, (i, j) in zip(axs[2:], [(1, 2), (1, 3)]):
        ax.scatter(dc[:, i], dc[:, j], c=a_.obs.pseudotime_age, s=3); ax.set_xlabel(f'DC{i+1}'); ax.set_ylabel(f'DC{j+1}')
    plt.savefig(f"output/pt_axis_{t}.png", dpi=60, bbox_inches='tight'); plt.close()

# ---------------- donor-level tests ----------------
rng = np.random.default_rng(0)
def perm_spear(x, y, nperm=100000):
    x = np.asarray(x); y = np.asarray(y); r0 = spearmanr(x, y)[0]; n = len(x); rx = rankdata(x); ry = rankdata(y)
    if n <= 8:
        cnt = tot = 0
        for p in itertools.permutations(range(n)):
            cnt += abs(np.corrcoef(rx, ry[list(p)])[0, 1]) >= abs(r0) - 1e-12; tot += 1
        return r0, cnt / tot, 'exact'
    cnt = 1
    for _ in range(nperm): cnt += abs(np.corrcoef(rx, rng.permutation(ry))[0, 1]) >= abs(r0) - 1e-12
    return r0, cnt / (nperm + 1), f'perm{nperm}'
dons, tests = [], []
for t in RUN:
    o = PT[t].obs[['sample', 'age', 'sex', 'disease_status', 'healthy', 'age_group', 'pseudotime_age']].copy(); o['sample'] = o['sample'].astype(str)
    g = o.groupby('sample').agg(age=('age', 'first'), sex=('sex', 'first'), disease_status=('disease_status', 'first'), healthy=('healthy', 'first'),
                                age_group=('age_group', 'first'), n_cells=('age', 'size'), mean_pseudotime=('pseudotime_age', 'mean'),
                                median_pseudotime=('pseudotime_age', 'median')).reset_index()
    g.insert(1, 'cell_type', t); dons.append(g); r = {'cell_type': t, 'n_donors_all': len(g)}
    for tag, sub in [('all', g), ('healthy', g[g.healthy.astype(bool)])]:
        sub = sub.reset_index(drop=True)
        rho, p, m = perm_spear(sub.age, sub.mean_pseudotime)
        r.update({f'spearman_rho_{tag}': rho, f'spearman_p_{tag}': p, f'p_method_{tag}': m, f'n_donors_{tag}': len(sub)})
        loo = [spearmanr(sub.drop(i).age, sub.drop(i).mean_pseudotime)[0] for i in sub.index]
        r[f'loo_rho_min_{tag}'] = min(loo); r[f'loo_rho_max_{tag}'] = max(loo)
        yg = sub[sub.age_group == 'young'].mean_pseudotime; od = sub[sub.age_group == 'old'].mean_pseudotime
        r.update({f'mwu_p_{tag}': mannwhitneyu(od, yg, method='exact').pvalue, f'mean_pt_young_{tag}': yg.mean(), f'mean_pt_old_{tag}': od.mean(),
                  f'n_young_{tag}': len(yg), f'n_old_{tag}': len(od)})
    sub = g[g['sample'] != ROOT]; r['spearman_rho_all_excl_root_donor'] = spearmanr(sub.age, sub.mean_pseudotime)[0]
    r['same_sign_loo_all'] = bool(np.sign(r['loo_rho_min_all']) == np.sign(r['loo_rho_max_all'])); r['post_hoc_reversal'] = False
    r.update({k: v for k, v in diag[t].items() if k != 'root_rhos'}); r['root_rhos'] = diag[t]['root_rhos']
    r['median_same_donor_knn_frac'] = float(np.median(inp[t].obs.same_donor_frac))
    r.update({'n_pcs': info[t]['npc'], 'n_hvg': info[t]['n_hvg'], 'n_cells': PT[t].n_obs, 'cap_per_donor': elig[t]['cap'], 'seed_cells': SEED, 'seed_palantir': 0}); tests.append(r)
donor_check = pd.concat(dons, ignore_index=True); donor_check['sex'] = donor_check.sex.astype(str); donor_check['healthy'] = donor_check.healthy.astype(bool)
donor_check.to_csv(f"{OUT}/pseudotime_donor_check.csv", index=False)
tests = pd.DataFrame(tests)
tests['axis_follows_age'] = (tests.spearman_rho_all > 0) & (tests.spearman_p_all < 0.05) & (tests.spearman_rho_healthy > 0) & (tests.loo_rho_min_all > 0)
tests.to_csv(f"{OUT}/pseudotime_age_tests.csv", index=False)
sys.path.insert(0, "src/08_report"); import figures as rf
rf.fig_pseudotime_by_age(pd.read_csv(f"{OUT}/pseudotime_donor_check.csv"), f"{OUT}/fig7_pseudotime_by_age.png")
fig, axs = plt.subplots(len(RUN), 1, figsize=(11, 3.4 * len(RUN)))
for ax, t in zip(axs, RUN):
    o = PT[t].obs[['sample', 'age', 'pseudotime_age']].copy(); o['sample'] = o['sample'].astype(str)
    order = o.groupby('sample').age.first().sort_values().index
    ax.violinplot([o.loc[o['sample'] == s, 'pseudotime_age'].values for s in order], showmedians=True); ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels([f"{s[-4:]}\n{int(o.loc[o['sample'] == s, 'age'].iloc[0])}" for s in order], fontsize=8); ax.set_title(t)
plt.tight_layout(); plt.savefig(f"{OUT}/pseudotime_donor_violins.png", dpi=60); plt.close()

# ---------------- genes, regulons, hub TFs (per-donor Spearman, no imputation) ----------------
def donor_rhos(M, pt, donors, min_cells=20):
    res = {}
    for d in pd.unique(donors):
        i = np.flatnonzero(donors == d)
        if len(i) < min_cells: continue
        R = rankdata(M[i], axis=0); p = rankdata(pt[i]); R = R - R.mean(0); p = p - p.mean()
        den = np.sqrt((R ** 2).sum(0)) * np.sqrt((p ** 2).sum())
        with np.errstate(all='ignore'): r = (R * p[:, None]).sum(0) / den
        r[den == 0] = np.nan; res[d] = r
    return pd.DataFrame(res).T
def summarize(R, minfrac=0.8):
    n = R.notna().sum(0); med = R.median(0); sgn = np.sign(med); same = (np.sign(R) == sgn.values[None, :]).sum(0)
    return pd.DataFrame({'median_rho': med, 'mean_rho': R.mean(0), 'n_donors': n, 'n_pos': (R > 0).sum(0), 'n_neg': (R < 0).sum(0),
                         'n_same_sign': same, 'frac_same_sign': same / n, 'consistent': (same / n >= minfrac) & (n >= 5) & (med.abs() > 0)})
hub = pd.read_csv(G + "hub_tfs.csv"); seed1 = pd.read_csv(G + "regulons_cardiomyocytes_seed1.csv")
reg_s0 = pd.read_csv(G + "regulons_cardiomyocytes.csv").set_index('regulon')
def seed1_status(rn):
    if rn in set(seed1.regulon): return 'True'
    return 'False' if rn in reg_s0.index else 'not_tested'
genes_out, reg_out, hub_out = [], [], []
for t in RUN:
    ct = TAGS[t]; ad = PT[t]; pt = ad.obs.pseudotime_age.values.astype(float); donors = ad.obs['sample'].astype(str).values
    follows = bool(tests.set_index('cell_type').loc[t, 'axis_follows_age']); lbl = '' if follows else 'axis does not follow age'
    F = full[t]; assert (F.obs_names == ad.obs_names).all()
    mk = markers_for(ct); mk_sym = set(mk.symbol)
    sex = (F.var.symbol.isin(['XIST', 'TSIX'])) | (F.var.chrom.astype(str) == 'Y')
    gsel = F.var.index[(F.var.index.isin(ad.var_names) | F.var.symbol.isin(mk_sym)) & ~sex.values]
    S = summarize(donor_rhos(F[:, gsel].X.toarray(), pt, donors)); S.index = gsel
    S['gene_id'] = gsel; S['symbol'] = F.var.loc[gsel, 'symbol'].values; S['in_hvg'] = S.gene_id.isin(ad.var_names).values
    mkd = mk.drop_duplicates('symbol').set_index('symbol')
    S['is_age_marker'] = S.symbol.isin(mk_sym).values; S['age_marker_direction'] = S.symbol.map(mkd.direction).values; S['age_marker_robust'] = S.symbol.map(mkd.robust).values
    S['axis_direction'] = np.where(S.median_rho > 0, 'up', 'down')
    S['direction_matches_age_marker'] = np.where(S.is_age_marker, S.axis_direction == S.age_marker_direction, np.nan)
    S.insert(0, 'cell_type', t); S['axis_follows_age'] = follows; S['label'] = lbl; genes_out.append(S.reset_index(drop=True))
    au = pd.read_parquet(G + f"aucell_{t}.parquet"); rg = pd.read_csv(G + f"regulons_{t}.csv")
    common = au.index.intersection(ad.obs_names)
    cnt = pd.Series(donors, index=ad.obs_names).loc[common].value_counts().reindex(sorted(set(donors))).fillna(0).astype(int)
    rg = rg[rg.n_targets >= 10]; regs = [x for x in rg.regulon if x in au.columns]
    ptc = pd.Series(pt, index=ad.obs_names).loc[common].values; dc_ = pd.Series(donors, index=ad.obs_names).loc[common].values
    SR = summarize(donor_rhos(au.loc[common, regs].values.astype(float), ptc, dc_)); SR.index = regs
    SR.insert(0, 'cell_type', t); SR['regulon'] = regs; SR['tf'] = rg.set_index('regulon').loc[regs, 'tf'].values; SR['n_targets'] = rg.set_index('regulon').loc[regs, 'n_targets'].values
    SR['n_cells_matched'] = len(common); SR['n_cells_aucell'] = len(au); SR['matched_cells_per_donor'] = ";".join(f"{k[-4:]}:{v}" for k, v in cnt.items())
    h = hub[hub.cell_types == ct]; SR['hub_tf'] = SR.tf.isin(set(h.TF)).values
    SR['axis_direction'] = np.where(SR.median_rho > 0, 'up', 'down'); SR['axis_follows_age'] = follows; SR['label'] = lbl
    SR['found_in_seed1'] = [seed1_status(r_) for r_ in SR.regulon] if t == 'cardiomyocytes' else 'not_tested'
    reg_out.append(SR.reset_index(drop=True))
    for _, r in h.iterrows():
        rn = f"{r.TF}(+)"
        row = dict(cell_type=t, TF=r.TF, regulon=rn, direction_activity=r.direction_activity, activity_change_all=r.activity_change_all,
                   diff_old_minus_young_all=r.diff_old_minus_young_all, spearman_rho_age_all_grn=r.spearman_rho_all,
                   holds_healthy_only=r.holds_healthy_only, hub_reason=r.hub_reason, axis_follows_age=follows, label=lbl)
        if rn in SR.index:
            x = SR.loc[rn]; row.update(median_rho_pseudotime=x.median_rho, n_donors=x.n_donors, n_same_sign=x.n_same_sign, consistent=bool(x.consistent),
                                       direction_along_pseudotime='rises' if x.median_rho > 0 else 'falls')
            row['agrees_with_direction_activity'] = bool((x.median_rho > 0) == (r.direction_activity == 'up_with_age'))
            row['agrees_with_activity_change_all_sign'] = bool((x.median_rho > 0) == (r.diff_old_minus_young_all > 0))
        else: row['note'] = 'regulon not in AUCell or <10 targets'
        row['found_in_seed1'] = seed1_status(rn) if t == 'cardiomyocytes' else 'not_tested'
        hub_out.append(row)
pd.concat(genes_out, ignore_index=True).to_csv(f"{OUT}/pseudotime_genes.csv", index=False)
pd.concat(reg_out, ignore_index=True).to_csv(f"{OUT}/pseudotime_regulons.csv", index=False)
pd.DataFrame(hub_out).to_csv(f"{OUT}/pseudotime_hub_tfs.csv", index=False)

# ---------------- final checks on saved files ----------------
for t in RUN:
    a_ = sc.read_h5ad(f"{OUT}/pseudotime_{t}.h5ad"); C = a_.layers['counts']; C = C.toarray() if sp.issparse(C) else np.asarray(C)
    assert (C >= 0).all() and np.allclose(C, np.round(C)) and 'X_umap' in a_.obsm and 'pseudotime_age' in a_.obs and 'symbol' in a_.var
print("done")
