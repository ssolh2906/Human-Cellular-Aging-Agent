#ST
# Agent-generated final script for stage 'bubbletree', run 20261206_162350.
# Results: analysis_results/bubbletree_20261206_162350
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261206_162350.py

import os, json, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings('ignore')

meta = {str(m['sample_id']): m for m in json.load(open('data/broad/metadata.json'))}
RES = {s: 0.5 for s in meta}
RES['1936'] = 0.8   # 0.5 gave one bubble with 46% of cells
AGE_CUT = 55        # young < 55 <= old (median split, gap between 53 and 58)

run_dir = bt.make_run_dir()
print(run_dir)
rows = []
for s in meta:
    p = f'output/processed_h5ad/Sample_{s}_processed.h5ad'
    if not os.path.exists(p):
        rows.append(dict(sample=s, status='missing file')); print('missing', p); continue
    try:
        a = sc.read_h5ad(p)
        a.obs['age_group'] = pd.Categorical(['young' if float(x) < AGE_CUT else 'old' for x in a.obs['age']],
                                            categories=['young', 'old'])
        sc.tl.leiden(a, resolution=RES[s], random_state=0, key_added='leiden',
                     flavor='igraph', n_iterations=2, directed=False)
        v = a.obs['leiden'].value_counts()
        print(s, a.n_obs, dict(v))
        tree = bt.build_bubbletree(a, name=f'Sample_{s}', group_cols=['age_group'],
                                   numeric_cols=('total_counts', 'n_genes_by_counts', 'pct_counts_is_mt'))
        bt.save_tree(tree, run_dir)
        a.write_h5ad(p)
        rows.append(dict(sample=s, age=a.obs['age'].iloc[0], tissue=a.obs['tissue'].iloc[0],
                         age_group=a.obs['age_group'].iloc[0], resolution=RES[s], n_bubbles=len(v),
                         largest_share=round(v.max() / a.n_obs, 3), status='ok'))
        del a, tree; gc.collect()
    except Exception as e:
        rows.append(dict(sample=s, status=f'failed: {e}')); print(s, 'FAILED', e)
print(pd.DataFrame(rows).to_string())
