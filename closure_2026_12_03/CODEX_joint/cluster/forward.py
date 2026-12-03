"""Replay ZN4 with an added Weyl surface density before offsets and reduced shear."""
import os
from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
src0 = (here/"extract.py").read_text().split("# Capture the linear operator")[0]
exec(compile(src0, "extract.py", "exec"))

fn = '''
_ops = np.load(os.environ["TRANSFER_OPERATORS"])
def addition(i, foot, hk, pp):
    if SHAPE["s"] != "S" or ETA_USE["v"] != ETA:
        return 0.
    amplitude = {"canonical":1.44864246576, "alt":1.59252414705}[foot]
    R = NX["NS2"]["RF"]
    if os.environ["TRANSFER_MODE"] == "point":
        m = _ops["/".join((str(FSTAR),foot,hk,"mass"))][i] / 5e10
        b = .25 * m**(1./6)
        return KG*amplitude*np.sqrt(m)*(1/np.hypot(R,b)-1/np.hypot(R,6.5*b))
    m = np.maximum(pp["Mb"] / (5e10 * MSUNE), 1.e-30)
    b = .25 * m**(1./6)
    x = RG / b
    enclosed = 4.e12*MSUNE*amplitude*np.sqrt(m)*b*(6.5*np.arctan(x/6.5)-np.arctan(x))
    density = np.gradient(enclosed, RM) / (4*np.pi*RM**2)
    assert density.min() >= 0 and np.isclose(m[-1],m[-2],rtol=1.e-8)
    # Outside the projection grid the enclosed baryon mass is constant.
    # Integrate the density of the corresponding fixed-mass profile to infinity.
    zmax = np.sqrt(RG[-1]**2 - R**2)
    def outside(core):
        s = np.hypot(R,core)
        return 2*np.arctan(s/zmax)/(np.pi*s)
    tail = KG*amplitude*np.sqrt(m[-1])*(outside(b[-1])-outside(6.5*b[-1]))
    return P_(density) + tail
'''

if __name__ == "__main__":
    mode = sys.argv[1]
    assert mode in ("point", "enclosed")
    os.environ["TRANSFER_OPERATORS"] = str(here/"operators.npz")
    os.environ["TRANSFER_MODE"] = mode
    hook = "def dvecN(i, foot, hk, Msrc):"
    before = 'So = O_(P_(rho), pp["dmpc"]); Pp = A_(DS_(So))'
    after = before.replace("P_(rho)", "P_(rho) + addition(i, foot, hk, pp)")
    gas = gasfile("BASE") + f"sub({hook!r}, {(fn + hook)!r})\nsub({before!r}, {after!r})\n"
    output = {}
    for fs in ("0.034","0.0615"):
        data = run(fs, "fs", gas, SH)
        saved = json.loads((rtg/"cache_jobs"/f"BASE_{fs}.json").read_text())
        for foot in FEET2:
            for hk, rows in cellsf(data, foot).items():
                assert len(rows) == 15
                for k,v in rows.items():
                    ref = saved["cells"][foot][hk][k]
                    for key in ("meas","s"):
                        assert abs(v[key] - ref[key]) < 1e-9
                    assert abs((v["meas"]-v["pred"])/v["s"]-v["Z"]) < 1e-9
                    output["/".join((fs,foot,hk,k))] = dict(base=ref["Z"], z=v["Z"], pred=v["pred"])
                print(mode,fs,foot,hk,max((abs(v["Z"]),k) for k,v in rows.items()),flush=True)
    with open(sys.argv[2], "x") as stream:
        json.dump(output,stream,indent=2,allow_nan=False)
