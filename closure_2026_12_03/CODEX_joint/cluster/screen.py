"""Fast two-key sensitivity approximation for an enclosed-mass shear law.

Only for finding parameters. A full replay grades candidates. Uses an exact
shell kernel with 24-point quadrature and a continuous GC2 mass profile.
"""
from pathlib import Path
import json
import numpy as np
from .transfer import obs, cluster, valid, temp, mass, radius

here = Path(__file__).resolve().parent
ops = np.load(here/"operators.npz")
baseline = json.loads((here/"enclosed/result.json").read_text())
lookup = dict(zip([str(n).strip() for n in cluster["NAME"]], cluster["R500"]))
size = np.array([lookup[str(n).strip()] for n in obs["name"]])/1.e3


def build(key):
    fs, foot, hk, band = key.split("/")
    op = key.rsplit("/", 1)[0]
    sel = {"G-MID-T3":valid & (temp == 2),"G-OUT-M3":mass == 2,
           "G-OUT-all":valid}[band]
    ix = [3,4,5] if band == "G-MID-T3" else [6,7]
    W = 1/obs["E"][sel,list(obs["hkeys"]).index(hk)][:,ix]**2
    m = ops[op+"/mass"][sel]
    total = ops[op+"/total"][sel]
    qd = (m/(obs["Mgas500"][sel]*(1+float(fs))*10**.005))**.4
    R5 = size[sel]*qd
    u, w = np.polynomial.legendre.leggauss(24)
    u = np.r_[0, (u+1)/2]
    w = w/4 * (1-u[1:])/(1+u[1:])
    r = radius[ix,None]/np.sqrt(1-u**2)
    y = r/R5[:,None,None]
    k = 3 - 2.7774425603108597
    norm = 1-.15*np.arctan(1/.15)
    rel = np.where(y<=1,(y-.15*np.arctan(y/.15))/norm,
                   1+(y**k-1)/(k*(1+.15**2)*norm))
    deriv = np.where(y<=1,y**3/(y**2+.15**2)/norm,y**k/((1+.15**2)*norm))
    high = (total/m)[:,None,None]
    dlog = np.where(rel < high,deriv/rel,0)
    m = np.minimum(rel,high)*m[:,None,None]/5.e10
    root = np.sqrt(m)

    def estimate(b0=.25,p=1/6,ratio=6.5,width=0.):
        b = b0*m**p
        c = b+width if width > 0 else ratio*b
        q = p*b/c if width > 0 else p
        def term(core, power):
            x = r/core
            M = root*core*np.arctan(x)
            dM = M*((.5+power)*dlog)+root*r/(1+x*x)*(1-power*dlog)
            return M[:,:,0] - dM[:,:,1:]@w
        return np.sum((term(c,q)-term(b,p))*W/radius[ix]**2)

    a = baseline[key]
    norm0 = estimate()
    return lambda *args: a["base"] + (a["z"]-a["base"])*estimate(*args)/norm0


mid = build("0.034/canonical/h0686/G-MID-T3")
outer = build("0.0615/alt/h0686/G-OUT-all")
heavy = build("0.034/canonical/h0672/G-OUT-M3")
