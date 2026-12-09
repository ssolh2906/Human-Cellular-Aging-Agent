#ST
# Agent-generated final script for stage 'bubbletree', run 20261209_022252.
# Results: analysis_results/bubbletree_20261209_022252
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261209_022252.py

import gc, json, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings("ignore")

RES_DIR = "analysis_results/bubbletree_20261209_022252"
QC_DIR = "analysis_results/qc_20261209_021504"   # qc stage used (all 20 samples ok)
CUT = 55          # young < 55 <= old (median age is 55.5)
GRID = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2]

meta = json.load(open("data/broad/metadata.json"))
ids = [m["sample_id"] for m in meta]
ag = pd.DataFrame({"sample": [f"Sample_{m['sample_id']}" for m in meta],
                   "age": [float(m["age"]) for m in meta],
                   "tissue": [m["tissue"] for m in meta]})
ag["age_group"] = np.where(ag.age < CUT, "young", "old")
ag.to_csv(f"{RES_DIR}/age_groups.csv", index=False)
grp = ag.set_index("sample")["age_group"]

run_dir = bt.make_run_dir()
print(run_dir)

def lei(a, res):
    sc.tl.leiden(a, resolution=res, random_state=0, key_added="leiden",
                 flavor="igraph", n_iterations=2, directed=False)

def pick(a):
    # lowest resolution giving 10-16 bubbles with largest <= 25% of cells; else 0.8
    for res in GRID:
        lei(a, res)
        vc = a.obs.leiden.value_counts()
        if 10 <= len(vc) <= 16 and vc.iloc[0] / a.n_obs <= 0.25:
            return res
    return 0.8

summ = {}
for i in ids:
    name = f"Sample_{i}"
    f = f"output/processed_h5ad/{name}_processed.h5ad"
    try:
        a = sc.read_h5ad(f)
    except Exception as e:
        print("missing/failed", name, e); continue
    res = pick(a)
    lei(a, res)
    a.obs["age_group"] = grp[name]
    tree = bt.build_bubbletree(a, name=name, group_cols=["age_group"])
    bt.save_tree(tree, run_dir)
    a.write_h5ad(f)
    vc = a.obs.leiden.value_counts()
    summ[name] = dict(res=res, bubbles=len(vc), largest=vc.iloc[0] / a.n_obs)
    print(name, summ[name], vc.tolist())
    del a, tree; gc.collect()

# report figure (heart donors)
import sys
sys.path.insert(0, "src/08_report")
import figures as rf
donors = rf.load_donors(age_groups=rf.read_age_groups(RES_DIR))
rf.fig_donors(donors, f"{RES_DIR}/fig1_donors.png")
# decision log was written by hand from `summ` and the grouping notes
