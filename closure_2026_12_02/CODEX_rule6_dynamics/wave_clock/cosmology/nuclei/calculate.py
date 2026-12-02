"""Build AlterBBN from the authors' pinned archive and test the clock on both calibrations."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
import tempfile

import numpy as np
import scipy

from plasma import HERE, Plasma, ThermalWave
from even import GROW

PUBLISHED_SHA = "2bcb7d2e3f4a74f59cd589e60f0923892bb90296a793f80016897405920c5fae"
OBS = np.array([.2458, 2.513e-5])
ERROR = np.array([.0013, .028e-5])


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(archive, space):
    if digest(archive) != PUBLISHED_SHA:
        raise ValueError("Unexpected AlterBBN v2.2 source archive")
    src = space / "src"
    with tarfile.open(archive) as tar:
        for entry in tar:
            path = Path(entry.name)
            if (entry.isfile() and path.parts[:2] == ("alterbbn_v2.2", "src")
                    and ".." not in path.parts and path.suffix in (".c", ".h", ".tab", ".dat")):
                out = space.joinpath(*path.parts[1:])
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(tar.extractfile(entry).read())
    executable = space / "network"
    cc = shutil.which("cc")
    command = [cc, "-O2", "-std=gnu99", "-I", str(src), str(HERE/"network.c"),
               *[str(src/(k+".c")) for k in ("bbn", "bbnrate", "general", "cosmodel")],
               "-lm", "-o", str(executable)]
    subprocess.run(command, check=True)
    return executable


def network(executable, eta, mode, start, table, cov=False):
    result = subprocess.check_output([str(executable), str(eta), str(mode), str(start),
                                      str(table), str(int(cov))], text=True, timeout=240)
    values = [float(x) for x in result.strip().split()]
    assert len(values) == (5 if cov else 2) and np.all(np.isfinite(values))
    out = dict(Y4=values[0], D_over_H=values[1], start_MeV=start, solver=mode)
    if cov:
        y, d, yd = values[2:]
        ncov = np.array([[y, yd], [yd, d]])
        assert min(np.linalg.eigvalsh(ncov)) > 0
        total = ncov + np.diag(ERROR**2)
        delta = np.array(values[:2]) - OBS
        out.update(nuclear_covariance=ncov.tolist(), chi2_two_abundances=float(delta@np.linalg.solve(total,delta)))
    return out


def test_model(exe, space, plasma, foot, mass, eta, primary=True):
    model = ThermalWave(foot, mass, plasma)
    checkpoints = [.03,.05,.08,.1,.3,.55,.8,1.,2.,5.,10.]
    t = np.unique(np.r_[np.geomspace(.00015,20.,481),checkpoints])
    data = model.history(t,100. if primary else 40.,rtol=2e-8 if primary else 2e-9)
    path = space/(foot+str(mass)+str(primary)+".txt")
    np.savetxt(path,np.c_[t[::-1]/1000,data[::-1,1]])
    center = network(exe, eta, 1, 8., path)
    check = {str(val):dict(w=float(row[3]),scalar_over_radiation=float(row[2]),
                           H_over_radiation=float(np.sqrt(1+row[2])))
             for val in checkpoints for row in data[t==val]}
    result = dict(network=center,epochs=check,max_relative_energy_residual=max(data[:,4]),
                  later_dust_continuation_below_MeV=float(np.exp(np.interp(
                      np.log(100. if primary else 40.)+np.log(model.astar),
                      np.log(plasma.scale[::-1]),plasma.log_temperature[::-1]))))
    if primary and mass in (1e-20, 3e-19, 1e-18):
        result["late_pressure_bound"] = model.pressure_bound(100.)["w_abs_z100_3400"]
        result["recombination_energy_per_unit_charge"] = model.run(100.)["C1c"]
        result["network"] = network(exe, eta, 1, 8., path, True)
        result["start_4"] = network(exe, eta, 1, 4., path)
        result["start_12"] = network(exe, eta, 1, 12., path)
        result["solver_2"] = network(exe, eta, 2, 8., path)
        thin = space/"thinned.txt"
        np.savetxt(thin,np.c_[t[::-2]/1000,data[::-2,1]])
        result["thinned"] = network(exe, eta, 1, 8., thin)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--out",type=Path,default=HERE/"results.json")
    args=parser.parse_args()
    archive=args.archive.resolve()
    plasma=Plasma()
    fits=json.loads(GROW.read_text())["footings"]
    results={}
    with tempfile.TemporaryDirectory() as tmp:
        space=Path(tmp)
        exe=build(archive,space)
        for foot in ("canonical","alt"):
            # Equation (5) of Yeh et al. at fiducial Yp=.245. Its binding correction is below .1%.
            eta=1e-10*fits[foot]["inputs"]["fit"]["ob"]/.0036529
            reference=network(exe,eta,1,8.,"zero",True)
            rows={}
            for mass in (1e-20,3e-20,1e-19,3e-19,1e-18):
                rows[str(mass)]=test_model(exe,space,plasma,foot,mass,eta)
                print(foot,mass,rows[str(mass)]["network"],flush=True)
            results[foot]=dict(eta=eta,zero=reference,masses=rows,
                              launch_control=test_model(exe,space,Plasma(210),foot,1e-20,eta,False))
    files=[HERE/"calculate.py",HERE/"plasma.py",HERE/"network.c",HERE.parent/"even/even.py",
           HERE.parent/"background/background.py",GROW]
    root=HERE.parents[4]
    obj=dict(footings=results,observations=dict(Y4=OBS[0],D_over_H=OBS[1],
                                                sigma_Y4=ERROR[0],sigma_D_over_H=ERROR[1]),
             published_alterbbn_sha256=PUBLISHED_SHA,
             versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
             sources={str(p.relative_to(root)):digest(p) for p in files})
    args.out.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
