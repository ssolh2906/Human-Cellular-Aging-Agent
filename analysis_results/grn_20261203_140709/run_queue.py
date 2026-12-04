import subprocess, time, sys, json
OUT="analysis_results/grn_20261203_140709"
def run(n, suffix="", seed=0):
    nm=n+suffix; t0=time.time()
    with open(f"{OUT}/scenic_{nm}.log","w") as lf:
        rc=subprocess.call([".venv-scenic/Scripts/python.exe","src/04_grn/run_scenic.py","--expr",f"{OUT}/scenic_input/{n}.parquet","--name",nm,"--out",OUT,"--seed",str(seed),"--workers","8"],stdout=lf,stderr=subprocess.STDOUT)
    with open(f"{OUT}/runtimes.txt","a") as f: f.write(f"{nm}\t{time.time()-t0:.0f}\t{rc}\n")
    return rc
for n in sys.argv[1:]:
    if run(n)!=0: break
