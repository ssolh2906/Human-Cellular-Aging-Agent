#ST
# Agent-generated final script for stage 'bubbletree', run 20261203_112745.
# Results: analysis_results/bubbletree_20261203_112745
# Run from the project root: python src/03_bubbletree/pipeline/bubbletree_20261203_112745.py

import os, gc, warnings
import numpy as np, pandas as pd, scanpy as sc
import bubbletree as bt
warnings.filterwarnings("ignore")

IDS = [1931,1932,1933,1934,1935,1936,1939,1940,1941,1943,1945,1946,1950,
       3443,3444,3447,3450,3455,3458,3460]
RES = {s: 0.5 for s in IDS}
RES[1936] = 0.8   # at 0.5 one bubble held 46% of cells
AGE_CUT = 50      # young < 50, old >= 50 (largest gap in donor ages: 44 -> 50)

run_dir = bt.make_run_dir()
print(run_dir)
os.makedirs("output", exist_ok=True)

def run_sample(sid):
    p = f"output/processed_h5ad/Sample_{sid}_processed.h5ad"
    if not os.path.exists(p):
        print("MISSING", p); return None
    a = sc.read_h5ad(p)
    sc.tl.leiden(a, resolution=RES[sid], random_state=0, flavor="igraph",
                 n_iterations=2, directed=False, key_added="leiden")
    a.obs["age_group"] = pd.Categorical(["young" if float(x) < AGE_CUT else "old" for x in a.obs["age"]])
    sizes = a.obs["leiden"].value_counts()
    tree = bt.build_bubbletree(a, name=f"Sample_{sid}", group_cols=["age_group"])
    bt.save_tree(tree, run_dir)
    bt.plot_bubbletree(tree, color_by="n_cells", save_path=f"output/bubbletree_Sample_{sid}.png")
    a.write_h5ad(p)   # adds leiden + age_group only; X, counts, PCA unchanged
    print(sid, a.obs["age_group"].iloc[0], RES[sid], len(sizes), round(100 * sizes.max() / a.n_obs, 1))
    del a, tree; gc.collect()

for s in IDS:
    try:
        run_sample(s)
    except Exception as e:
        print("FAIL", s, e)
