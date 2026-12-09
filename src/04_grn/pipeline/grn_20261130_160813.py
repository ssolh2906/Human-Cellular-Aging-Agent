#ST
# Agent-generated final script for stage 'grn', run 20261130_160813.
# Results: analysis_results/grn_20261130_160813
# Run from the project root: python src/04_grn/pipeline/grn_20261130_160813.py

"""Heart SCENIC stage: matrices -> run_scenic.py (.venv-scenic) -> regulon age tests -> hub TFs.
Run from project root in the main env. Reproduces analysis_results/grn_20261130_160813/."""
import glob, json, os, re, subprocess, sys, warnings
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')

OUT = 'analysis_results/grn_20261130_160813'
DE = 'analysis_results/de_markers_20261130_125238'
SEED = 0
os.makedirs(f'{OUT}/scenic_input', exist_ok=True)
tag = lambda s: re.sub(r'[^a-z0-9]+', '_', s.lower()).strip('_')

meta = {f"Sample_{d['sample_id']}": d for d in json.load(open('data/broad/metadata.json'))}
heart = [s for s, d in meta.items() if d['tissue'] == 'heart']
files = [f for f in sorted(glob.glob('output/processed_h5ad/*_processed.h5ad'))
         if os.path.basename(f).replace('_processed.h5ad', '') in heart]
print('age markers from', DE)
m = pd.read_csv(f'{DE}/age_markers.csv'); m['cts'] = m.cell_types.str.split(';')
marker_syms = set(m.symbol)
tfs = set(l.strip() for l in open('data/scenic/allTFs_hg38.txt') if l.strip())

# ---- obs table
obs = []
for f in files:
    a = sc.read_h5ad(f, backed='r'); obs.append(a.obs[['sample', 'age', 'disease_status', 'tissue', 'age_group', 'cell_type']].copy()); a.file.close()
obs = pd.concat(obs)
tab = pd.crosstab(obs.cell_type, obs['sample'])
donor_age = obs.groupby('sample')[['age', 'age_group', 'disease_status']].first()

# ---- step 1: choose cell types
cand = sorted(set(c for x in m.cell_types for c in x.split(';')))
plan = {}
for ct in cand:
    ok = tab.loc[ct][tab.loc[ct] >= 20]
    ng = donor_age.loc[ok.index, 'age_group'].value_counts()
    if ng.get('young', 0) >= 2 and ng.get('old', 0) >= 2:
        plan[ct] = dict(donors=list(ok.index), cap=int(max(200, np.percentile(ok.values, 25))))
print({k: v['cap'] for k, v in plan.items()})

# ---- step 2: matrices
allsym = set()
for f in files:
    a = sc.read_h5ad(f, backed='r'); allsym |= set(a.var['symbol'].astype(str)); a.file.close()
vocab = np.array(sorted(x for x in allsym if not re.match(r'^ENSG\d+', x))); vidx = {g: i for i, g in enumerate(vocab)}
pieces = {ct: [] for ct in plan}; cellinfo = {ct: [] for ct in plan}
rng = np.random.default_rng(0)
for f in files:
    s = os.path.basename(f).replace('_processed.h5ad', '')
    a = sc.read_h5ad(f)
    sy = a.var['symbol'].astype(str).values
    keep = np.where(~pd.Series(sy).str.match(r'^ENSG\d+').values)[0]
    cols = np.array([vidx[x] for x in sy[keep]])
    G = sp.csr_matrix((np.ones(len(cols), dtype=np.float32), (np.arange(len(cols)), cols)), shape=(len(cols), len(vocab)))  # sums shared symbols
    for ct, p in plan.items():
        if s not in p['donors']: continue
        idx = np.where(a.obs.cell_type.values == ct)[0]
        if len(idx) > p['cap']: idx = np.sort(rng.choice(idx, p['cap'], replace=False))
        pieces[ct].append((sp.csr_matrix(a.X[idx])[:, keep] @ G).tocsr().astype(np.float32))
        cellinfo[ct].append(pd.DataFrame({'cell': [f"{s}_{b}" for b in a.obs_names[idx]], 'sample': s}))
for ct in plan:
    X = sp.vstack(pieces[ct]).tocsr(); ci = pd.concat(cellinfo[ct], ignore_index=True)
    frac = np.asarray((X > 0).mean(0)).ravel()
    isTF = np.array([g in tfs for g in vocab]); isM = np.array([g in marker_syms for g in vocab])
    kg = (frac >= 0.10) | (isTF & (frac >= 0.05)) | (isM & (frac > 0))
    pd.DataFrame(X[:, np.where(kg)[0]].toarray(), index=ci.cell.values, columns=vocab[kg]).astype('float32').to_parquet(f'{OUT}/scenic_input/{tag(ct)}.parquet')
    ci.to_csv(f'{OUT}/scenic_input/{tag(ct)}_cells.csv', index=False)

# ---- step 3: SCENIC, one at a time (cardiomyocytes also with seed 1)
py = '.venv-scenic/Scripts/python.exe'
def run(name, expr, seed):
    with open(f'{OUT}/scenic_{name}.log', 'w') as lf:
        rc = subprocess.run([py, 'src/04_grn/run_scenic.py', '--expr', expr, '--name', name, '--out', OUT, '--seed', str(seed), '--workers', '8'],
                            stdout=lf, stderr=subprocess.STDOUT).returncode
    if rc: sys.exit(f'run_scenic failed for {name}, see {OUT}/scenic_{name}.log')
for ct in plan:
    if not os.path.exists(f'{OUT}/aucell_{tag(ct)}.parquet'):
        run(tag(ct), f'{OUT}/scenic_input/{tag(ct)}.parquet', SEED)
if not os.path.exists(f'{OUT}/aucell_cardiomyocytes_seed1.parquet'):
    run('cardiomyocytes_seed1', f'{OUT}/scenic_input/cardiomyocytes.parquet', 1)

# ---- step 4/5: activity tests and marker overlap
def markers_for(ct):
    sub = m[m.cts.apply(lambda l: ct in l)]
    return set(sub[sub.direction == 'up'].symbol), set(sub[sub.direction == 'down'].symbol)

def age_tests(ct, name=None):
    t = tag(ct); name = name or t
    reg = pd.read_csv(f'{OUT}/regulons_{name}.csv'); auc = pd.read_parquet(f'{OUT}/aucell_{name}.parquet')
    ci = pd.read_csv(f'{OUT}/scenic_input/{t}_cells.csv').set_index('cell')
    auc = auc[reg[reg.n_targets >= 10].regulon.tolist()]
    d = auc.groupby(ci.loc[auc.index, 'sample'].values).mean(); d.index.name = 'sample'
    long = d.reset_index().melt('sample', var_name='regulon', value_name='mean_aucell')
    long['cell_type'] = ct; long = long.join(donor_age, on='sample')
    rows = []
    for r, g in long.groupby('regulon'):
        row = dict(cell_type=ct, regulon=r)
        for lab, gg in [('all', g), ('healthy', g[g.disease_status == 'normal'])]:
            y = gg[gg.age_group == 'young'].mean_aucell; o = gg[gg.age_group == 'old'].mean_aucell
            row[f'n_young_{lab}'] = len(y); row[f'n_old_{lab}'] = len(o)
            row[f'diff_old_minus_young_{lab}'] = o.mean() - y.mean() if len(y) and len(o) else np.nan
            ok = len(y) >= 2 and len(o) >= 2
            row[f't_p_{lab}'] = stats.ttest_ind(o, y, equal_var=False).pvalue if ok else np.nan
            row[f'mwu_p_{lab}'] = stats.mannwhitneyu(o, y).pvalue if ok else np.nan
            if len(gg) >= 4: row[f'spearman_rho_{lab}'], row[f'spearman_p_{lab}'] = stats.spearmanr(gg.age, gg.mean_aucell)
            else: row[f'spearman_rho_{lab}'] = row[f'spearman_p_{lab}'] = np.nan
        rows.append(row)
    res = pd.DataFrame(rows)
    for c in ['t_p_all', 't_p_healthy', 'spearman_p_all', 'spearman_p_healthy']:
        ok = res[c].notna(); res.loc[ok, c.replace('_p_', '_fdr_')] = multipletests(res.loc[ok, c], method='fdr_bh')[1]
    return res, long

def overlap(ct):
    reg = pd.read_csv(f'{OUT}/regulons_{tag(ct)}.csv'); reg = reg[reg.n_targets >= 10]
    up, down = markers_for(ct)
    genes = set(pd.read_parquet(f'{OUT}/scenic_input/{tag(ct)}.parquet').columns)
    up &= genes; down &= genes; allm = up | down; N = len(genes); rows = []
    for _, r in reg.iterrows():
        tg = set(r.targets.split(';')); u = sorted(tg & up); d = sorted(tg & down); k = len(u) + len(d)
        p = stats.fisher_exact([[k, len(tg) - k], [len(allm) - k, N - len(tg) - (len(allm) - k)]], alternative='greater')[1]
        rows.append(dict(cell_type=ct, regulon=r.regulon, tf=r.tf, n_targets=r.n_targets, n_up_markers=len(u), n_down_markers=len(d),
                         up_markers=';'.join(u), down_markers=';'.join(d), fisher_p=p, n_markers_in_matrix=len(allm), n_genes_matrix=N))
    o = pd.DataFrame(rows); o['fisher_fdr'] = multipletests(o.fisher_p, method='fdr_bh')[1]; return o

R, L, O = [], [], []
for ct in plan:
    r, l = age_tests(ct); R.append(r); L.append(l); O.append(overlap(ct))
res = pd.concat(R, ignore_index=True); long = pd.concat(L, ignore_index=True); ov = pd.concat(O, ignore_index=True)
long['sex'] = long['sample'].map(lambda s: meta[s]['sex'])
long[['cell_type', 'sample', 'regulon', 'mean_aucell', 'age', 'age_group', 'disease_status', 'sex']].to_csv(f'{OUT}/regulon_activity_donor.csv', index=False)
res.to_csv(f'{OUT}/regulon_age_tests.csv', index=False); ov.to_csv(f'{OUT}/regulon_marker_overlap.csv', index=False)

# hub TFs
h = ov.merge(res, on=['cell_type', 'regulon'], how='left')
h['large_regulon'] = h.n_targets >= h.groupby('cell_type').n_targets.transform(lambda s: s.quantile(.9))
h['n_markers'] = h.n_up_markers + h.n_down_markers
h['act_dir_all'] = np.where(h.diff_old_minus_young_all > 0, 'up_in_old', 'down_in_old')
h['act_sig_all'] = (h.t_p_all < 0.05) | (h.spearman_p_all < 0.05)
h['holds_healthy_only'] = (np.sign(h.diff_old_minus_young_healthy) == np.sign(h.diff_old_minus_young_all)) & (np.sign(h.spearman_rho_healthy) == np.sign(h.spearman_rho_all))
h['hub'] = (h.fisher_p < 0.05) | (h.n_markers >= 2) | (h.large_regulon & h.act_sig_all)
hub = h[h.hub].copy(); hub['n_hub_cell_types_for_tf'] = hub.groupby('tf').cell_type.transform('nunique')
hub = hub.sort_values(['n_markers', 'fisher_p'], ascending=[False, True])
cols = ['tf', 'cell_type', 'n_targets', 'n_up_markers', 'n_down_markers', 'up_markers', 'down_markers', 'fisher_p', 'fisher_fdr', 'act_dir_all',
        'diff_old_minus_young_all', 't_p_all', 'spearman_rho_all', 'spearman_p_all', 'diff_old_minus_young_healthy', 't_p_healthy',
        'spearman_rho_healthy', 'spearman_p_healthy', 'holds_healthy_only', 'large_regulon', 'n_hub_cell_types_for_tf']
hub[cols].to_csv(f'{OUT}/hub_tfs.csv', index=False)

# seed stability (cardiomyocytes)
r0 = pd.read_csv(f'{OUT}/regulons_cardiomyocytes.csv'); r1 = pd.read_csv(f'{OUT}/regulons_cardiomyocytes_seed1.csv')
print('regulons seed0/seed1/shared:', len(r0), len(r1), len(set(r0.regulon) & set(r1.regulon)))
res1, _ = age_tests('cardiomyocytes', 'cardiomyocytes_seed1')
res[res.cell_type == 'cardiomyocytes'].merge(res1, on='regulon', suffixes=('', '_s1'))[
    ['regulon', 'diff_old_minus_young_all', 't_p_all', 'diff_old_minus_young_all_s1', 't_p_all_s1']].to_csv(f'{OUT}/cardiomyocytes_seed_stability_age_tests.csv', index=False)
print('done; hub rows:', len(hub))
