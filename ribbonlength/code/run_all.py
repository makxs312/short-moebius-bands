"""Runs all checks of the paper in parallel (standard library only, about a minute on
ten cores) and writes results.txt.  Every run is determined by its seed."""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE=os.path.dirname(os.path.abspath(__file__))
JOBS=["constants.py","knotinv.py","convergence_check.py","tube_lemma.py 60000"]
JOBS+=[f"strip_geometry.py {s} 500 mid" for s in (1,2,3)]+[f"strip_geometry.py {s} 500" for s in (4,5,6)]
JOBS+=[f"folded_test.py {m} {s} {n}" for m,n in (("stack",40),("tri",30)) for s in (1,2,3)]
JOBS+=["folded_test.py penta 0 0 1.03","folded_test.py penta 0 0 3.0"]+[f"folded_test.py control {s} 10" for s in (1,2,3,4)]
JOBS+=["folded_test.py torus 2 360","folded_test.py torus 3 360","folded_test.py torus 4 180","folded_test.py torus 5 90"]
def run(job):
    r=subprocess.run([sys.executable,"-B"]+job.split(),cwd=HERE,capture_output=True,text=True); return job,r.returncode,r.stdout+r.stderr
with ThreadPoolExecutor(os.cpu_count() or 4) as ex: res=list(ex.map(run,JOBS))
text="".join(f"$ python3 {j}\n{o.rstrip()}\n\n" for j,_,o in res); bad=[j for j,c,_ in res if c]
text+=f"{len(res)-len(bad)} of {len(res)} programs finished without a failed assertion\n"
open(os.path.join(HERE,"results.txt"),"w").write(text); print(text); sys.exit(bool(bad))
