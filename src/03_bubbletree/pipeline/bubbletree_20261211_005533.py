#ST
# Agent-generated final script for stage 'bubbletree', run 20261211_005533.
# Results: analysis_results/bubbletree_20261211_005533
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261211_005533.py

import json, os, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
import sys
sys.path.insert(0, "src/08_report")
import figures as rf
warnings.filterwarnings("ignore")

OUT = "analysis_results/bubbletree_20261211_005533"
os.makedirs(OUT, exist_ok=True)
TISSUES = ["brain", "heart"]
CUTS = {"heart": 53.0, "brain": 50.0}   # youngest age counted as old, per tissue
RES = 0.5

meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
meta = meta[meta.tissue.isin(TISSUES)].copy()
meta["sample"] = "Sample_" + meta.sample_id.astype(str)
meta["age"] = meta.age.astype(float)
meta["age_cut"] = meta.tissue.map(CUTS)
meta["age_group"] = np.where(meta.age >= meta.age_cut, "old", "young")
meta[["sample", "age", "tissue", "age_group", "age_cut"]].sort_values(["tissue", "age"]).to_csv(f"{OUT}/age_groups.csv", index=False)
ag = meta.set_index("sample")

run_dir = bt.make_run_dir()
print(run_dir)

def run(s, res=RES):
    p = f"output/processed_h5ad/{s}_processed.h5ad"
    if not os.path.exists(p):
        print(s, "missing"); return
    a = sc.read_h5ad(p)
    for k in ["leiden", "age_group"]:
        if k in a.obs:
            del a.obs[k]
    while True:
        sc.tl.leiden(a, resolution=res, random_state=0, flavor="igraph", n_iterations=2, directed=False)
        if a.obs.leiden.nunique() > 20 and res > 0.15:
            res = round(res - 0.2, 2); continue
        break
    a.obs["leiden"] = a.obs["leiden"].astype(str).astype("category")
    a.obs["age_group"] = pd.Categorical([ag.loc[s, "age_group"]] * a.n_obs, categories=["young", "old"])
    print(s, res, a.obs.leiden.value_counts().values.tolist(), flush=True)
    tree = bt.build_bubbletree(a, name=s, group_cols=["age_group"])
    bt.save_tree(tree, run_dir)
    a.write_h5ad(p)
    del a, tree; gc.collect()

for s in sorted(ag.index):
    try:
        run(s)
    except Exception as e:
        print(s, "FAILED", e)

ags = rf.read_age_groups(OUT)
for t in TISSUES:
    d = rf.load_donors(tissue=t, age_groups=ags)
    rf.fig_donors(d, f"{OUT}/fig1_donors_{t}.png")
