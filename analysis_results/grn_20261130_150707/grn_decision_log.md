# GRN / SCENIC (heart): BLOCKED, nothing was run

- Age markers: analysis_results/de_markers_20261130_125238/ (43 markers). 13 heart donors present; brain skipped.
- Resources present in data/scenic/: allTFs_hg38.txt, motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl, two hg38 *.genes_vs_motifs.rankings.feather files.
- `import pyscenic` works (0.12.1) and `arboreto.algo` imports. But `pyscenic.utils`, `pyscenic.prune`, `pyscenic.aucell`, `pyscenic.transform` and `ctxcore` fail with:
  `ModuleNotFoundError: No module named 'pkg_resources'`
  (setuptools is missing or too new in .venv; setuptools>=81 removed pkg_resources). cisTarget pruning and AUCell cannot run.
- Per the task rules I did not install packages or write a workaround. No outputs were produced.
- Fix: put a setuptools that still ships pkg_resources into the .venv (e.g. setuptools<81), then re-run this stage.
