"""Post-hoc search for a shared cored isothermal shear response."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize


root = Path("closure_2026_12_03/CODEX_joint")
gal = json.loads((root / "galaxy/run/result.json").read_text())
data = np.array(gal["data"])
r = np.array(gal["radius_mpc"])
lens = Path("real_research/data/lensing_rar")
cv = np.loadtxt(lens / "brouwer2021_rar/Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")
cov = (cv[:, 4] / cv[:, 6]).reshape(4,4,15,15).transpose(0,2,1,3)
C = cov[:,3:,:,3:].reshape(48,48)
W = np.linalg.inv(C)
groups = np.tile([0,0,1,1,2,2,3,3,3,4,4,4],4)
indices = [np.where(groups == j)[0] for j in range(5)]
Ws = [np.linalg.inv(C[np.ix_(ix,ix)]) for ix in indices]
G = 6.6743e-11 * 1.98847e30 / 3.0857e25
M0 = 5e10
amps = {f: np.sqrt(M0 * a * 3.0857e13/G) / 4e9
        for f,a in [("canonical",9.3603e-11),("alt",1.1312e-10)]}
sample = np.load(lens/"lr_lenses.npz")
lms, lm, typ = sample["logM"], np.log10(sample["Mgal"]), sample["typ"]
limits = [8.5,10.3,10.6,10.8,11.]
edges = np.arange(8.,12.01,.05)
centres = (edges[1:]+edges[:-1])/2

def stack(shift):
    ratio = 10**(np.r_[centres, centres+shift]+.095) / M0
    weights = []
    for a,b in zip(limits, limits[1:]):
        use = (lms>=a) & (lms<b)
        counts = [np.histogram(lm[use & (typ == t)], edges)[0] for t in (0,1)]
        weights.append(np.concatenate(counts) / use.sum())
    weights = np.array(weights)
    valid = weights.sum(axis=0)>0
    assert np.allclose(weights.sum(axis=1),1.)
    return ratio[valid,None],weights[:,valid]

stacks = {"CENTRAL":stack(.15), "FAVOURABLE":stack(.24)}
base = {key: np.array(v["baseline_host"])+v["environment"] for key,v in gal["cases"].items()}

def shape(R,x,b0,p,q):
    core = b0*x**p
    s = np.sqrt(R**2+core**2)
    return x**q*R**2 / (s*(s+core)**2)

def kernel(R,x,b0,p,q,ratio,width):
    a = shape(R,x,b0,p,q)
    if ratio is not None:
        a = a - shape(R,x,b0*ratio,p,q)
    if width is not None:
        assert ratio is None
        a = a - shape(R,x,b0*x**p+width,0.,q)
    return a

def projection(R,x,b0,p,q,ratio,width,area):
    if not area:
        return kernel(R,x,b0,p,q,ratio,width)
    edges = np.geomspace(.03,3.,16)[3:] if R.size==12 else transfer.edges
    left, right = edges[:-1], edges[1:]
    nodes, wt = np.polynomial.legendre.leggauss(16)
    total = 0.
    for t,w in zip(nodes,wt):
        rad = (left+right + (right-left)*t)/2
        total += w*rad/(left+right) * kernel(rad,x,b0,p,q,ratio,width)
    return total

def galaxy(b0,p,q=.5,factor=1.,ratio=None,width=None,corner="CENTRAL",area=False):
    x,weights = stacks[corner]
    delta = (weights @ projection(r,x,b0,p,q,ratio,width,area)).ravel()
    scores = {}
    for f,amp in amps.items():
        model = base[f+"/"+corner]+factor*amp*delta
        residual = data-model
        z = [residual[ix] @ w @ model[ix]/np.sqrt(model[ix] @ w @ model[ix])
             for ix,w in zip(indices,Ws)]
        scores[f] = dict(chi2=np.einsum("i,ij,j",residual,W,residual),z=z)
    return scores

sys.path.insert(0,str(root/"cluster"))
import transfer
transfer.obs = {k:transfer.obs[k] for k in transfer.obs.files}
tables = dict(np.load(root/"cluster/operators.npz"))

def cluster(b0,p,q=.5,factor=1.,ratio=None,width=None,mode="mass",area=False,verify=False):
    slopes = {}
    def delta(obs,R,h,fs,f):
        prefix = f"{fs}/{f}/{h}/"
        x = tables[prefix+mode][:,None]/M0
        extra = amps[f]*factor*projection(R,x,b0,p,q,ratio,width,area)
        err = obs["E"][:,list(obs["hkeys"]).index(h)]
        weighted = np.where(err < 1e8,extra/err**2,0)
        for j,(band,ix) in enumerate([("MID",slice(3,6)),("OUT",slice(6,8))]):
            y = weighted[:,ix].sum(axis=1)
            step = tables[prefix+"op"][j] @ y
            if verify:
                ok = transfer.valid
                kt = transfer.kt[ok]
                X = np.c_[np.ones(len(kt)),np.log10(kt/np.median(kt))]
                D = tables[prefix+"denom"][ok,j+1]
                direct = np.linalg.solve(X.T @ (D[:,None]*X), X.T @ y[ok])[1]
                assert np.isclose(direct,step,rtol=1e-8)
            key = "G-"+band+"-b"
            row = transfer.cases[fs][f][h][key]
            slopes[f"{f}/{fs}/{h}/{key}"] = row["Z"] - step/row["s"]
        return extra
    scores = {k:v["z_unit"] for k,v in transfer.response(delta).items()}
    assert len(scores)==104 and len(slopes)==16
    return scores | slopes

def search(level,finite=False):
    def params(v):
        return [v[0],v[1],v[3] if level>=2 else .5,v[2] if level>=1 else 1.,
                v[-2] if finite else None]
    def losses(v):
        x = params(v)
        rows = galaxy(*x)
        stats = [np.sqrt(a["chi2"]/gal["threshold"]) for a in rows.values()]
        stats += [abs(z)/2 for a in rows.values() for z in a["z"]]
        stats += [abs(z)/2 for z in cluster(*x).values()]
        return np.array(stats)
    initial = [.28,.19,.9,.45][:2+level]+[2.]
    bounds = [(.05,.6),(0.,.25),(.3,1.4),(.25,.65)][:2+level]+[(0.,5.)]
    if finite:
        initial.insert(-1,6.)
        bounds.insert(-1,(1.01,40.))
    sol = minimize(lambda v:v[-1],initial,bounds=bounds,
                   constraints=[dict(type="ineq",fun=lambda v:v[-1]-losses(v))],
                   method="SLSQP",options=dict(maxiter=40,ftol=1e-8))
    x = params(sol.x)
    cl = cluster(*x)
    worst = max(cl,key=lambda k:abs(cl[k]))
    return dict(success=bool(sol.success), loss=float(losses(sol.x).max()), params=x,
                worst=worst,z=cl[worst],galaxy=galaxy(*x))

if __name__ == "__main__":
    def projected(R):
        def density(z):
            return 2/np.pi*(1/(R*R+z*z+.25**2)-1/(R*R+z*z+1.625**2))
        return quad(density,0.,np.inf)[0]
    for radius in r:
        avg = 2*quad(lambda R:R*projected(R),0.,radius)[0]/radius**2
        test = kernel(radius,1.,.25,1/6,.5,6.5,None)
        assert np.isclose(test,avg-projected(radius),rtol=1e-7)
    params = [.25,1/6,.5,1.,6.5]
    result = dict(witness=params, central=galaxy(*params),
                  favourable=galaxy(*params,corner="FAVOURABLE"),
                  central_area=galaxy(*params,area=True),
                  pivot_extra_msun={f:2*np.pi*1e12*A*.25*5.5 for f,A in amps.items()})
    result["cluster"] = {name:cluster(*params,mode=mode,area=area,verify=True)
                         for name,mode,area in [("r500","mass",False),("total","total",False),
                                                 ("area","mass",True)]}
    alt = [.23,.2,.5,1.,None,1.2]
    result["second"] = dict(params=alt,central=galaxy(*alt),
                            favourable=galaxy(*alt,corner="FAVOURABLE"),
                            cluster_total=cluster(*alt,mode="total",verify=True),
                            cluster_r500=cluster(*alt,mode="mass",verify=True))
    for gs,cs in [(result["central"],result["cluster"]["r500"]),
                  (result["second"]["central"],result["second"]["cluster_total"])]:
        assert all(a["chi2"]<=gal["threshold"] and max(map(abs,a["z"]))<=2 for a in gs.values())
        assert max(map(abs,cs.values()))<=2
    for label,level,finite in [("fixed_amplitude",0,False),("free_amplitude",1,False),
                               ("free_power",2,False),("finite_fixed",0,True)]:
        result[label] = search(level,finite)
    report = json.dumps(result,indent=2,allow_nan=False)
    if len(sys.argv)>1:
        with open(sys.argv[1],"x") as out:
            print(report,file=out)
    else:
        print(report)
