"""Recheck TVS1 at correlated, source-derived size/tide pairs."""
import importlib.util
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.optimize import linprog

root = Path.cwd()
path = root / "deepseek_push/DR4_CLOSURE_2026_12_09/tools/probe_twovar_screen.py"
spec = importlib.util.spec_from_file_location("probe", path)
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)
alt = root / "closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.py"
ns = {"__file__": str(alt)}
exec(compile(alt.read_text().split("# ---------------- counter ----------------")[0], str(alt), "exec"), ns)
G, MS, AU = (ns[name] for name in ("G", "MS", "AU"))

def point(radius, mass, target):
    return (math.log10(radius), math.log10(2*G*mass/radius**3), target)

def coupled_points(foot, p4_target=0):
    ss = [point(r*AU, MS, 0) for r in (.387,.723,1,1.524,5.204,9.58)]
    wb = [point(r*AU, m*MS, 1) for r in np.geomspace(2000,30000,35)
          for m in np.geomspace(.5,2.5,9)]
    p4 = ns["gc_obj"]("Pal 4",foot)
    pal = [point(r,m,p4_target) for r in p4["r"] for m in p4["M"]]
    dwarfs = [point(d["a"], (ml*d["L"]+1.33*d["MHI"])*MS, 1)
              for d in ns["DWR"] for ml in (2,3)]
    sparc = [point(s["r"], s["M"], 1) for s in ns["SPO"] if s["gbar"]<ns["A0"][foot]]
    return np.array(ss+wb+pal+dwarfs+sparc), [len(t) for t in (ss,wb,pal,dwarfs,sparc)]

def box_points():
    return np.array([(x,y,v) for (xs,ys,v) in probe.CLASSES.values()
                     for x in np.linspace(*xs,12) for y in np.linspace(*ys,12)])

def coefficients(x,y,d,axis="both"):
    x,y=probe.scaled(x,y)
    cx,cy=chebvander(x,d),chebvander(y,d)
    if axis=="x": return cx
    if axis=="y": return cy
    return np.array([cx[:,i]*cy[:,j] for i in range(d+1) for j in range(d+1-i)]).T

def solve(rows,d,axis="both"):
    xy=np.meshgrid(np.linspace(*probe.XS,60),np.linspace(*probe.YS,60))
    domain=coefficients(xy[0].ravel(),xy[1].ravel(),d,axis)
    train=coefficients(rows[:,0],rows[:,1],d,axis)
    vals=rows[:,2]
    # Relax only the anchor thresholds, keeping the published 0 <= S <= 1 domain grid.
    design=np.column_stack([np.vstack([train*(1-2*vals[:,None]),domain,-domain]),
                            np.r_[-np.ones(len(train)),np.zeros(2*len(domain))]])
    rhs=np.r_[-vals,np.ones(len(domain)),np.zeros(len(domain))]
    obj=np.r_[np.zeros(design.shape[1]-1),1.]
    res=linprog(obj,A_ub=design,b_ub=rhs,bounds=[(None,None)]*(len(obj)-1)+[(0,None)],method="highs")
    assert res.status==0,res.message
    assert np.max(design@res.x-rhs)<2e-7
    return float(res.fun)

print("Original scipy status, 2D degrees 1-6:", [probe.feasible_2d(d)[0].status for d in range(1,7)])
print("Threshold tolerance ≤ .02 required")
print("Rectangle margins, degree 1-6:", [round(solve(box_points(),d),6) for d in range(1,7)])
for foot in ("canonical","alt"):
    rows,sizes=coupled_points(foot)
    print(foot,"counts SS/WB/P4/DW/SP",sizes,
          "correlated margins", [round(solve(rows,d),6) for d in range(1,7)])
    print(foot,"Pal 4 law-consistent, degree 1-6", [round(solve(coupled_points(foot,1)[0],d),6) for d in range(1,7)])
print("Reported size-only check, scaled basis, degree 1-9:", [round(solve(box_points(),d,"x"),6) for d in range(1,10)])
print("Unreported tide-only check, scaled basis, degree 1-12:", [round(solve(box_points(),d,"y"),6) for d in range(1,13)])
