"""Check all complete patches at a finer timestep and two shorter softenings."""
import ctypes
import json
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import check


def main():
    assembly=check.REGISTRY
    setup_path=check.grow.CLA/"cla2_setup.json"
    rows=[r for r in json.loads(assembly.read_text()) if r["z"]==.3]
    setup=json.loads(setup_path.read_text())
    states=[check.prepare(r,setup) for r in rows]
    with tempfile.TemporaryDirectory(dir=HERE,prefix=".refine-") as tmp:
        native=check.compile_field(tmp)
        dest=Path(tmp)/"spherical.so"
        subprocess.run(["clang++","-O3","-std=c++17","-shared","-fPIC",str(HERE/"spherical.cpp"),"-o",str(dest)],check=True)
        f=ctypes.CDLL(str(dest)).evolve
        f.argtypes=[ctypes.c_int]*3+[ctypes.c_double,check.FP,check.FP,check.IP,check.FP,check.FP,check.FP,check.FP,check.FP]
        f.restype=ctypes.c_int
        result=[]
        def run(task):
            row,state,soft=task
            try:
                data=check.integrate(f,native,row,state,"full",2.5,soft)
                data.pop("curve");data["status"]="passed"
                return data
            except RuntimeError as err:
                return dict(status="domain failure",group=row["group"],seed=row["seed"],foot=row["foot"],soft_factor=soft,error=str(err))
        tasks=[(r,s,q) for q in (1,.75,.5) for r,s in zip(rows,states)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            for future in as_completed([pool.submit(run,task) for task in tasks]):
                d=future.result();result.append(d)
                print(d["group"],d["seed"],d["foot"],d["soft_factor"],d["status"],flush=True)
    result.sort(key=lambda d:(d["group"],d["seed"],d["foot"],d["soft_factor"]))
    (HERE/"refine.json").write_text(json.dumps(dict(refine_sha256=check.sha(Path(__file__)),rows=result),indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
