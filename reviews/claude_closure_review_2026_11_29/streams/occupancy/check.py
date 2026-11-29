"""Finite-time occupation of fixed spherical orbits, counting each native tracer once."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[4]
CLA = ROOT / "closure_2026_11_21/CLA2_clumpy_assembly_clean"
sys.path.insert(0, str(ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as xj

KMS = 1.0227121650537077e-3  # kpc/Myr per km/s
GYR = 1/(1000*KMS)            # Gyr per kpc/(km/s)


def target(rec, mta, z, foot):
    f = rec["F"]
    h = f["h"]

    def halo_at(lm):
        return f["halo_basics_z"](10**lm, f["L"]["conc"], f["dta_of"](z), f["Omz"](z))

    lm = np.log10(mta*h)
    halo = halo_at(brentq(lambda x: halo_at(x)["Mta"]/(mta*h)-1, lm-2, lm+1))
    _, _, info = xj.exact_fn(foot, z, xj.X.vstar(foot, z), xj.COL_K[3])(halo)
    assert info["regime"] == "galaxy"
    unit = 1000/((1+z)*h)
    R, T, rs = info["R_set"]*unit, halo["rta"]*unit, halo["rs"]*unit
    G, a0 = f["G"]*1000, f["A0MPC"][foot]/1000
    B = rec["Bar"](halo, foot, halo["rta"])/h
    S = (1-f["FB"])*mta
    mb = S/f["Xsh"](foot)
    rm = math.sqrt(G*mb/a0)

    def cold(r):
        return mb*(np.hypot(0.5, r/rm)-0.5)

    cj = cold(R)
    d = math.sqrt(G*cj/a0)
    norm = np.log1p(T/rs)-T/(T+rs)
    ref_R = S*(np.log1p(R/rs)-R/(rs+R))/norm
    scale = (S-cj)/(S-ref_R)
    k1, k2, GM = G*(mb+cj-scale*ref_R), G*(B-mb+scale*S)/norm, G*(B+S)
    assert 0 < d < R < T and B > mb and 0 < cj < S and scale > 0

    def nfw(x):
        return np.log1p(x/rs)/x

    def medium(x):
        return GM/T + k1*(1/x-1/T) + k2*(nfw(x)-nfw(T))

    def pol(x):
        return G*cj/d*np.arctanh(d/x)

    at_R = medium(R)-pol(R)
    def psi(x):
        low, high = x<R, x>=T
        mid = ~(low|high)
        v = np.empty_like(x)
        v[low] = at_R + G*(B-mb)/norm*(nfw(x[low])-nfw(R))
        v[mid] = medium(x[mid])-pol(x[mid])
        v[high] = GM/x[high]-pol(x[high])
        return v

    # Verify the force against the independently enclosed baryons and cold mass.
    x = np.geomspace(0.02*R, 15*T, 331)
    capped = np.minimum(x, T)
    shape = (np.log1p(capped/rs)-capped/(rs+capped))/norm
    bary = rec["Bar"](halo, foot, x/unit)/h
    np.testing.assert_allclose(bary, mb+(B-mb)*shape, rtol=3e-12)
    exterior = x >= R
    net = bary-mb
    net[exterior] = (bary[exterior]+cj+scale*(S*shape[exterior]-ref_R)
                     -cj/(1-(d/x[exterior])**2))
    eps = 6e-7
    force_mass = (psi(x*(1-eps))-psi(x*(1+eps)))*x/(2*eps*G)
    np.testing.assert_allclose(force_mass, net, rtol=7e-6)
    assert np.all(np.diff(x*net)>0)
    def radial_acceleration(x):
        capped = min(x, T)
        n = math.log1p(capped/rs)-capped/(capped+rs)
        mass = (B-mb)*n/norm
        if x >= R:
            mass += mb+cj+scale*(S*n/norm-ref_R)-cj/(1-(d/x)**2)
        return -G*mass/x**2
    return psi, cold, GM, R, T, S, radial_acceleration


def phase_primitive(s, period, dwell):
    # Signed integral from a pericentre, including every intervening visit.
    cycles = np.floor(s/period + 0.5)
    return cycles*dwell + np.clip(s-cycles*period, -dwell/2, dwell/2)


def intervals(s, period, dwell, bound, window):
    actual = np.maximum(0, np.minimum(s+window, dwell/2)-np.maximum(s, -dwell/2))
    upper = np.minimum(window, dwell)
    p, d = period[bound], dwell[bound]
    n = np.floor(window/p)
    upper[bound] = n*d+np.minimum(window-n*p, d)
    actual[bound] = phase_primitive(s[bound]+window, p, d)-phase_primitive(s[bound], p, d)
    assert np.all(actual >= -2e-8) and np.all(actual <= upper+2e-8) and np.all(upper <= window+2e-8)
    return actual/window, upper/window


def passage_times(psi, b, j2, left, right, edges, nodes):
    # Split where the force law changes. A sin-squared map handles either turning point.
    theta, weights = nodes
    times = np.zeros_like(left)
    for i in range(0, len(b), 512):
        sl = slice(i, i+512)
        lo = left[sl].copy()
        for brk in (*edges, np.inf):
            hi = np.maximum(lo, np.minimum(right[sl], brk))
            use = hi > lo
            span = (hi[use]-lo[use])[:, None]
            r = lo[use, None] + span*np.sin(theta)**2
            v2 = 2*(psi(r)-b[sl][use,None])-j2[sl][use,None]/r**2
            # An exactly turning launch can coincide with a numerically resolved root.
            # Only subintervals shorter than 1e-10 kpc can lose the speed sign to roundoff.
            tiny = span[:,0] < 1e-10
            assert np.all(v2[~tiny] > 0), (np.min(v2), span.min())
            part = np.sum(span*np.sin(2*theta)*weights/np.sqrt(np.where(v2>0,v2,1)), axis=1)
            times[sl][use] += part
            lo = hi
    return times*GYR


def evaluate(rec, snap, masses, z, foot, rho_turn, nodes, audit=None):
    dx = np.asarray(snap["x"], float)-snap["c"]
    r = np.linalg.norm(dx, axis=1)
    sort = np.argsort(r)
    enclosed = np.cumsum(masses[sort])+snap["Mbt"]
    i = np.flatnonzero(enclosed >= rho_turn*(4*np.pi/3)*r[sort]**3)[-1]
    within = r<=r[sort[i]]
    psi, cold, GM, R, T, stock, acceleration = target(rec, enclosed[i], z, foot)
    weight = masses*(stock/masses[within].sum())
    external_stock = float(weight[~within].sum())
    dv = np.asarray(snap["v"], float)
    bulk_mask = r < 0.1*snap["r200"]
    v = (dv-np.average(dv[bulk_mask],axis=0,weights=masses[bulk_mask]))/KMS
    b = psi(r)-(v*v).sum(axis=1)/2
    j2 = (np.cross(dx,v)**2).sum(axis=1)
    vr = np.sum(dx*v,axis=1)/r
    at_R = 2*(psi(np.array([R]))[0]-b)-j2/R**2
    use = (r<=R)|(at_R>0)
    total_labels = len(r)
    start_inside = {str(f):float(weight[r<=f*R].sum()/cold(f*R)) for f in (0.25,0.5,1.0)}
    r,b,j2,vr,weight,outside = [a[use] for a in (r,b,j2,vr,weight,~within)]
    bound = b>0
    assert np.all(r>0) and np.all(j2>0)
    def allowed(x, binding, angular):
        return 2*x*x*(psi(x)-binding)-angular >= 0
    left, right = np.zeros_like(r), r.copy()
    for _ in range(60):
        mid = (left+right)/2
        ok = allowed(mid,b,j2)
        left, right = np.where(ok,left,mid), np.where(ok,mid,right)
    peri = (left+right)/2
    left, right = r[bound].copy(), 2*GM/b[bound]
    assert np.all(right>=left) and not np.any(allowed(right,b[bound],j2[bound]))
    for _ in range(60):
        mid = np.sqrt(left*right)
        ok = allowed(mid,b[bound],j2[bound])
        left,right = np.where(ok,mid,left),np.where(ok,right,mid)
    apo = np.full_like(r,np.inf)
    apo[bound] = (left+right)/2
    def transit(mask, endpoint):
        return passage_times(psi,b[mask],j2[mask],peri[mask],endpoint,(R,T),nodes)
    period = np.full_like(r,np.inf)
    period[bound] = 2*transit(bound,apo[bound])
    signed_time = np.copysign(transit(np.ones_like(bound),r),vr)
    rows = []
    for fraction in (0.25,0.5,1.0):
        A = fraction*R
        fully = apo <= A
        crosses = (peri < A)&(~fully)
        dwell = 2*transit(crosses,np.full(crosses.sum(),A))
        p, s, bo = period[crosses],signed_time[crosses],bound[crosses]
        assert np.all(dwell<=p*(1+1e-9))
        assert np.array_equal(r[crosses]<=A,np.abs(s)<=dwell/2)
        mean = np.where(fully,1.,0.)
        mean[crosses] = dwell/p
        w = weight/cold(A)
        def parts(factors):
            return {name:float((w[mask]*factors[mask]).sum()) for name,mask in
                    (("total",np.ones_like(bound)),("outside_turnaround_at_launch",outside),
                     ("unbound_at_launch",~bound))}
        windows = {}
        for dur in (1,4,8):
            actual = fully.astype(float)
            upper = actual.copy()
            actual[crosses],upper[crosses] = intervals(s,p,dwell,bo,dur)
            windows[str(dur)] = {"actual":parts(actual),"upper":parts(upper)}
        if audit is not None and fraction == 1.0:
            audit(acceleration,r[crosses],vr[crosses],j2[crosses],A,bo,peri[crosses],
                  p,actual[crosses],outside[crosses])
        rows.append(dict(radius_over_R3=fraction, target_msun=float(cold(A)),
                         at_launch=start_inside[str(fraction)],mixed=parts(mean),Gyr=windows))
    return dict(labels=total_labels,labels_inside_turnaround=int(within.sum()),labels_with_access_to_R3=len(r),
                cold_outside_turnaround_msun=external_stock,initially_external_with_access=int(outside.sum()),
                R3_kpc=float(R),patch_turnaround_kpc=float(np.linalg.norm(dx[sort[i]])),target_turnaround_kpc=float(T),
                cold_inside_turnaround_msun=float(stock), apertures=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--order",type=int,default=40)
    parser.add_argument("--limit",type=int)
    args = parser.parse_args()
    grade = json.loads((CLA/"cla2_grade.json").read_bytes())
    setup = json.loads((CLA/"cla2_setup.json").read_bytes())
    draws = json.loads((CLA/"draws.json").read_bytes())
    rec = xj.X.rec()
    xj.install()
    x,w = np.polynomial.legendre.leggauss(args.order)
    nodes = ((x+1)*np.pi/4,w*np.pi/4)
    sources, rows = {}, []
    for group,seeds in grade["passed"].items():
        for seed in seeds:
            if args.limit and len(sources)>=args.limit:
                break
            lam = draws[group][str(seed)].get("lam",0)
            tag = f"cla2_H_M{float(group):g}_s{seed}_N44_e1"+(f"_l{lam:+.3f}" if lam else "")
            path = CLA/"runs"/(tag+".npz")
            sources[path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
            with np.load(path,allow_pickle=True) as source:
                masses = source["meta"].item()["mass"]
                snapshots = source["snaps"].item()
                for z in (0.,0.3):
                    snap = snapshots[f"z{z}"]
                    rec["set_z"](z)
                    for foot in xj.FOOTS:
                        row = evaluate(rec,snap,masses,z,foot,setup["rho_ta"][str(z)],nodes)
                        rows.append(dict(group=group,seed=seed,z=z,footing=foot,**row))
    args.output.write_text(json.dumps(dict(order=args.order,numpy=np.__version__,scipy=scipy.__version__,
        sources=sources,cells=rows),indent=1,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
