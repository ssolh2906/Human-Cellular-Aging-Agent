#ST
# Agent-generated final script for stage 'bubbletree', run 20261211_071828.
# Results: analysis_results/bubbletree_20261211_071828
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261211_071828.py

import json, gc, warnings, sys
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings('ignore')

OUT = 'analysis_results/bubbletree_20261211_071828'
meta = [m for m in json.load(open('data/broad/metadata.json')) if m['tissue'] == 'brain']
ids = [m['sample_id'] for m in meta]

# age groups: brain only, cut at 50 (largest gap in ages 35 -> 50)
CUT = 50
ag = pd.DataFrame([{'sample': f"Sample_{m['sample_id']}", 'age': int(float(m['age'])), 'tissue': 'brain'} for m in meta])
ag['age_group'] = np.where(ag.age >= CUT, 'old', 'young')
ag['age_cut'] = CUT
ag.to_csv(f'{OUT}/age_groups.csv', index=False)
agd = dict(zip(ag['sample'], ag.age_group))

RES = {s: 0.5 for s in ids}
RES[3460] = 0.8
run_dir = bt.make_run_dir()
print(run_dir)

def run(sid, res):
    nm = f"Sample_{sid}"
    p = f'output/processed_h5ad/{nm}_processed.h5ad'
    a = sc.read_h5ad(p)
    sc.tl.leiden(a, resolution=res, random_state=0, key_added='leiden', flavor='igraph', n_iterations=2, directed=False)
    a.obs['age_group'] = pd.Categorical([agd[nm]] * a.n_obs, categories=['young', 'old'])
    tree = bt.build_bubbletree(a, name=nm, group_cols=['age_group'])
    bt.save_tree(tree, run_dir)
    a.write_h5ad(p)
    vc = a.obs.leiden.value_counts()
    print(nm, res, len(vc), round(vc.max() / a.n_obs, 3), vc.sort_index().tolist())
    del a; gc.collect()

for sid in ids:
    try:
        run(sid, RES[sid])
    except FileNotFoundError:
        print('missing', sid)

sys.path.insert(0, "src/08_report")
import figures as rf
donors = rf.load_donors(tissue="brain", age_groups=rf.read_age_groups(OUT))
rf.fig_donors(donors, f"{OUT}/fig1_donors_brain.png")
