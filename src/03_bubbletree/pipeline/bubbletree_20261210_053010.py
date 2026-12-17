#ST
# Agent-generated final script for stage 'bubbletree', run 20261210_053010.
# Results: analysis_results/bubbletree_20261210_053010
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261210_053010.py

import os, json, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings("ignore")

OUT = "analysis_results/bubbletree_20261210_053010"   # qc used: analysis_results/qc_20261210_052247
os.makedirs(OUT, exist_ok=True)
CUT = 50                      # youngest age counted as old
DEFAULT_RES = 0.5
RES = {1936: 0.8}             # 46% of cells in one bubble at 0.5

meta = {m["sample_id"]: m for m in json.load(open("data/broad/metadata.json"))}
ag = pd.DataFrame([dict(sample=f"Sample_{s}", age=float(m["age"]), tissue=m["tissue"],
                        age_group="old" if float(m["age"]) >= CUT else "young", age_cut=CUT)
                   for s, m in meta.items()])
ag.to_csv(f"{OUT}/age_groups.csv", index=False)
grp = ag.set_index("sample")["age_group"]

run_dir = bt.make_run_dir()
print("run_dir", run_dir)

def run(sid):
    name = f"Sample_{sid}"
    p = f"output/processed_h5ad/{name}_processed.h5ad"
    if not os.path.exists(p):
        print("missing", p); return
    res = RES.get(sid, DEFAULT_RES)
    a = sc.read_h5ad(p)
    a.obs["age_group"] = pd.Categorical([grp[name]] * a.n_obs, categories=["young", "old"])
    sc.tl.leiden(a, resolution=res, random_state=0, key_added="leiden",
                 flavor="igraph", n_iterations=2, directed=False)
    vc = a.obs["leiden"].value_counts()
    tree = bt.build_bubbletree(a, name=name, group_cols=["age_group"])
    bt.save_tree(tree, run_dir)
    a.obs["leiden"] = a.obs["leiden"].astype(str).astype("category")
    a.write_h5ad(p)
    print(name, res, len(vc), round(vc.max() / a.n_obs * 100, 1), vc.tolist())
    del a, tree; gc.collect()

for sid in meta:
    run(sid)

# report figure
import sys; sys.path.insert(0, "src/08_report")
import figures as rf
donors = rf.load_donors(age_groups=rf.read_age_groups(OUT))
rf.fig_donors(donors, f"{OUT}/fig1_donors.png")
