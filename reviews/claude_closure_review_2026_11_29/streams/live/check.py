"""Full native CLA2 patch versus the turnaround-only live spherical cohort."""
import argparse
import ctypes
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
REFERENCE=HERE/"reference"
REGISTRY=REFERENCE/"params.json"
sys.path.insert(0,str(REFERENCE))
import native as grow
from native import compile_field,fields

FP=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
IP=np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(row,setup):
    inside_pos,inside_vel,params=grow.load(row,setup)
    with np.load(grow.CLA/"runs"/row["source"],allow_pickle=True) as archive:
        snap=archive["snaps"].item()["z0.3"]
        masses=archive["meta"].item()["mass"]
    pos=np.asarray(snap["x"],float)-snap["c"]
    rad=np.linalg.norm(pos,axis=1)
    vel=np.asarray(snap["v"],float)/grow.KMS
    aperture=rad<.1*snap["r200"]
    vel-=np.average(vel[aperture],axis=0,weights=masses[aperture])
    order=np.argsort(rad)
    inside=order[:len(inside_pos)]
    np.testing.assert_array_equal(pos[inside],inside_pos)
    np.testing.assert_allclose(vel[inside],inside_vel,atol=1e-10)
    np.testing.assert_allclose(masses*row["cold_weight"],params[8],rtol=1e-12)
    ex=np.ones(len(rad),np.int32);ex[inside]=0
    vr=np.einsum("ij,ij->i",vel,pos)/rad
    vt=np.linalg.norm(np.cross(pos,vel),axis=1)/rad
    return np.column_stack([rad,vr,vt]),ex,params


def integrate(f, native, row, initial, cohort, dt, soft):
    raw, flags, p=initial
    use=np.arange(len(raw)) if cohort=="full" else np.flatnonzero(flags==0)
    raw=np.ascontiguousarray(raw[use]); flags=np.ascontiguousarray(flags[use])
    p=np.r_[p,3.538];p[9]*=soft
    n=len(raw);steps=round(8000/dt);stride=round(50/dt)
    assert steps*dt==8000 and stride*dt==50
    curve=np.zeros((1+steps//stride,10))
    diag=np.zeros(3);res=np.zeros(n); radial_a=np.zeros(n);continuous=np.zeros(n)
    start=time.monotonic()
    code=f(n,steps,stride,dt*grow.KMS,p,raw,flags,curve,diag,res,radial_a,continuous)
    if code:
        raise RuntimeError(f"polarization pole at {diag[0]}")
    # TFD3's field at full amplitude minus its polarization = our t=0 field.
    x=np.column_stack([raw[:,0],np.zeros(n),np.zeros(n)])
    ref,_,_,_=fields(native,x,p,0,True)
    q=np.hypot(raw[:,0],p[9])
    rank=np.empty(n);rank[q.argsort()]=np.arange(n)+.5
    s=p[0]*p[8]*rank/(p[1]*q*q)
    np.testing.assert_allclose(radial_a,ref[:,0]-p[1]*s/(1-s)*raw[:,0]/q,atol=1e-10,rtol=1e-10)
    assert max(abs(ref[:,1:].ravel()))==0
    rm=np.sqrt(p[0]*p[2]/p[1]); radius=np.array([.25,.5,1.])*p[6]
    target=p[2]*(np.hypot(.5,radius/rm)-.5)
    curve[:,1:4]*=p[8]/target
    curve[:,4:6]*=p[8]/target[-1]
    curve[:,6]*=p[8]
    late=curve[:,0]>4
    mean=float(curve[late,3].mean())
    ext=float(curve[late,4].mean())
    assert abs(float(res.sum()*p[8]/p[7])-mean)<1e-12
    assert abs(float(res[flags==1].sum()*p[8]/p[7])-ext)<1e-12
    assert diag[2]<1e-10
    return dict(group=row["group"],seed=row["seed"],foot=row["foot"],source=row["source"],
                cohort=cohort,step_Myr=dt,soft_factor=soft,soft_kpc=p[9],tracers=n,
                initially_outside_turnaround=int(flags.sum()),cold_weight=row["cold_weight"],
                mass_per_label_Msun=p[8],edge_kpc=p[6],cold_target_at_edge_Msun=p[7],
                late_mean_over_target=mean,late_mean_profile=curve[late,1:4].mean(axis=0).tolist(),
                late_ext_launch_turnaround_over_target=ext,
                initial_exterior_with_any_late_visit=int(np.count_nonzero((flags==1)&(res>0))),
                initial_exterior_with_majority_late_visits=int(np.count_nonzero((flags==1)&(res>.5))),
                all_late_majority_over_target=float(np.count_nonzero(res>.5)*p[8]/p[7]),
                continuous_late_mean_over_target=float(continuous.sum()*p[8]/p[7]),
                continuous_exterior_residence_over_target=float(continuous[flags==1].sum()*p[8]/p[7]),
                continuous_exterior_with_any_visit=int(np.count_nonzero((flags==1)&(continuous>0))),
                continuous_exterior_majority=int(np.count_nonzero((flags==1)&(continuous>.5))),
                last_mass_over_target=float(curve[-1,3]),late_minmax=[float(curve[late,3].min()),float(curve[late,3].max())],
                max_s=diag[0],work_adjusted_energy_error=diag[1],max_angular_error=diag[2],
                runtime_seconds=round(time.monotonic()-start,2),curve=curve.tolist())


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--mode",choices=["base","fine","soft","pilot"],required=True)
    parser.add_argument("--jobs",type=int,default=3)
    args=parser.parse_args()
    if args.output.resolve().parent!=HERE:
        raise ValueError("place the output in this directory")
    assembly=REGISTRY
    setup_path=grow.CLA/"cla2_setup.json"
    rows=[r for r in json.loads(assembly.read_text()) if r["z"]==.3]
    assert len(rows)==14 and len(set(r['source'] for r in rows))==7
    if args.mode=="pilot":rows=rows[:1]
    setup=json.loads(setup_path.read_text())
    states=[prepare(r,setup) for r in rows]
    inputs=[assembly,setup_path,Path(grow.__file__),REFERENCE/"field.cpp",REFERENCE/"source_hashes.json",
            REFERENCE/"verify_params.py",HERE/"check.py",HERE/"spherical.cpp",HERE/"CONTRACT.txt"]
    inputs+=sorted({grow.CLA/"runs"/r["source"] for r in rows})
    hashes={str(p.relative_to(ROOT)):sha(p) for p in inputs}
    tasks=[]
    for row,state in zip(rows,states):
        cohorts=("inside","full") if args.mode in ("base","fine") else ("full",)
        for cohort in cohorts:
            tasks.append((row,state,cohort,5 if args.mode=="fine" else 10,.75 if args.mode=="soft" else 1.))
    with tempfile.TemporaryDirectory(dir=HERE,prefix=".build-") as tmp:
        native=compile_field(tmp)
        dest=Path(tmp)/"spherical.so"
        subprocess.run(["clang++","-O3","-std=c++17","-shared","-fPIC",str(HERE/"spherical.cpp"),"-o",str(dest)],check=True)
        f=ctypes.CDLL(str(dest)).evolve
        f.argtypes=[ctypes.c_int]*3+[ctypes.c_double,FP,FP,IP,FP,FP,FP,FP,FP]
        f.restype=ctypes.c_int
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures=[pool.submit(integrate,f,native,*a) for a in tasks]
            out=[]
            for future in as_completed(futures):
                r=future.result();out.append(r)
                print(r["source"],r["foot"],r["cohort"],round(r["late_mean_over_target"],5),
                      round(r["work_adjusted_energy_error"],6),r["runtime_seconds"],flush=True)
    assert all(sha(p)==hashes[str(p.relative_to(ROOT))] for p in inputs)
    out.sort(key=lambda r:(r["group"],r["seed"],r["foot"],r["cohort"]))
    data=dict(mode=args.mode,inputs_sha256=hashes,rows=out,software=dict(python=sys.version.split()[0],numpy=np.__version__,
              platform=platform.platform(),compiler=subprocess.check_output(["clang++","--version"],text=True).splitlines()[0]),
              curve_fields=["t_Gyr","M25/target25","M50/target50","M100/target100","initial_ext_turn_inside_R3/target",
                            "initial_ext_R3_inside_R3/target","M_inside_model_turn_Msun","external_work_kms2","energy_residual","amplitude"])
    args.output.write_text(json.dumps(data,separators=(",",":"),allow_nan=False)+"\n")


if __name__=="__main__":main()
