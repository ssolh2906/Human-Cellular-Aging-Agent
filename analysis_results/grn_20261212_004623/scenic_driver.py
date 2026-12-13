
import subprocess,time
for tg in ['heart_fibroblasts', 'heart_endocardial_cells', 'heart_cardiomyocytes', 'brain_oligodendrocytes', 'brain_astrocytes', 'brain_neurons', 'brain_oligodendrocyte_progenitor_cells', 'heart_pericytes', 'heart_macrophages', 'heart_smooth_muscle_cells']:
    t0=time.time()
    with open("analysis_results/grn_20261212_004623/scenic_"+tg+".log","w") as f:
        subprocess.run([".venv-scenic/bin/python","src/04_grn/run_scenic.py","--expr","analysis_results/grn_20261212_004623/scenic_input/"+tg+".parquet","--name",tg,"--out","analysis_results/grn_20261212_004623","--seed","0","--workers","8"],stdout=f,stderr=subprocess.STDOUT)
    open("analysis_results/grn_20261212_004623/scenic_"+tg+".time","w").write(str(time.time()-t0))
