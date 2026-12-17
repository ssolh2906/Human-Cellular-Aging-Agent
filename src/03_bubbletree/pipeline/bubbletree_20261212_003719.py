#ST
# Agent-generated final script for stage 'bubbletree', run 20261212_003719.
# Results: analysis_results/bubbletree_20261212_003719
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261212_003719.py

import os, json, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings("ignore")

out = "analysis_results/bubbletree_20261212_003719"
os.makedirs(out, exist_ok=True)
meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
meta = meta[meta.tissue.isin(["brain", "heart"])].copy()
meta["age"] = meta.age.astype(float)
meta["sample"] = "Sample_" + meta.sample_id.astype(str)
# per-tissue single age cut (age >= cut -> old)
meta["age_cut"] = meta.tissue.map({"brain": 50, "heart": 53})
meta["age_group"] = np.where(meta.age >= meta.age_cut, "old", "young")
ag = meta[["sample", "age", "tissue", "age_group", "age_cut"]].sort_values(["tissue", "age"])
ag.to_csv(f"{out}/age_groups.csv", index=False)
agd = ag.set_index("sample").age_group.to_dict()

run_dir = bt.make_run_dir()
print(run_dir)

def do(name):
    p = f"output/processed_h5ad/{name}_processed.h5ad"
    if not os.path.exists(p):
        print("missing", p); return
    a = sc.read_h5ad(p)
    a.obs["age_group"] = pd.Categorical([agd[name]] * a.n_obs, categories=["young", "old"])
    for r in [0.4, 0.6, 0.8, 1.0]:
        sc.tl.leiden(a, resolution=r, random_state=0, key_added="leiden",
                     flavor="igraph", n_iterations=2, directed=False)
        v = a.obs.leiden.value_counts()
        if 8 <= len(v) <= 16 and v.max() / a.n_obs <= 0.35:
            break
    print(name, "res", r, "n", len(v), "max%", round(100 * v.max() / a.n_obs, 1), dict(v))
    tree = bt.build_bubbletree(a, name=name, group_cols=["age_group"])
    bt.save_tree(tree, run_dir)
    a.obs["leiden"] = a.obs["leiden"].astype(str)
    a.write_h5ad(p)
    del a, tree; gc.collect()

for name in ag["sample"]:
    do(name)

import sys
sys.path.insert(0, "src/08_report")
import figures as rf
for t in ["brain", "heart"]:
    d = rf.load_donors(tissue=t, age_groups=rf.read_age_groups(out))
    rf.fig_donors(d, f"{out}/fig1_donors_{t}.png")
