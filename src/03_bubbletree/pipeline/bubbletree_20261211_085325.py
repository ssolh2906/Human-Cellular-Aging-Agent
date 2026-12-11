#ST
# Agent-generated final script for stage 'bubbletree', run 20261211_085325.
# Results: analysis_results/bubbletree_20261211_085325
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261211_085325.py

import os, json, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings("ignore")

OUT = "analysis_results/bubbletree_20261211_085325"
os.makedirs(OUT, exist_ok=True)
RES = 0.5
CUT = 53  # youngest age counted as old (heart)

meta = pd.DataFrame(json.load(open("data/broad/metadata.json")))
heart = meta[meta.tissue == "heart"].copy()
heart["age"] = heart.age.astype(float)
heart["sample"] = "Sample_" + heart.sample_id.astype(str)
heart["age_group"] = np.where(heart.age >= CUT, "old", "young")
heart["age_cut"] = CUT
heart[["sample", "age", "tissue", "age_group", "age_cut"]].to_csv(f"{OUT}/age_groups.csv", index=False)
grp = heart.set_index("sample").age_group

run_dir = bt.make_run_dir()
print(run_dir)

def run(s, res=RES):
    p = f"output/processed_h5ad/{s}_processed.h5ad"
    if not os.path.exists(p):
        print("missing", s); return
    a = sc.read_h5ad(p)
    for c in ["leiden", "age_group"]:
        if c in a.obs: del a.obs[c]
    sc.tl.leiden(a, resolution=res, random_state=0, flavor="igraph", n_iterations=2, directed=False)
    a.obs["age_group"] = pd.Categorical([grp[s]] * a.n_obs)
    tree = bt.build_bubbletree(a, name=s, group_cols=["age_group"])
    bt.save_tree(tree, run_dir)
    vc = a.obs.leiden.value_counts()
    print(s, len(vc), round(vc.max() / a.n_obs, 3), vc.tolist())
    a.write_h5ad(p)
    del a, tree; gc.collect()

for s in heart["sample"]:
    run(s)

import sys; sys.path.insert(0, "src/08_report")
import figures as rf
d = rf.load_donors(tissue="heart", age_groups=rf.read_age_groups(OUT))
rf.fig_donors(d, f"{OUT}/fig1_donors_heart.png")
