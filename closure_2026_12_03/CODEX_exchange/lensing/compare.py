"""Measure and project matched KiDS stacks from evolved cumulative excesses."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / "real_research/data/lensing_rar"
SLS1 = ROOT / "closure_2026_11_19/SLS1_second_law_lensing_search"
N_PATCH = 50
# Match the CFG116 staging convention exactly.
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
SI_TO_ESD = (KPC / 1000)**2 / MS
EDGES = np.geomspace(30., 3000., 16)
RADIAL_GRID = np.geomspace(4., 3001., 4097)


def primitive(x):
    """Integral of 2 pi R DeltaSigma dR for a unit uniform sphere, x=R/a."""
    z = np.sqrt(np.maximum(1.-x*x, 0.))
    return z**3/3 - 2*z + 2*np.log1p(z) + 2*np.log(np.maximum(x, 1.))


def table(r, mass):
    # Represent piecewise constant volume density as a signed sum of balls.
    density = np.diff(mass, axis=-1, prepend=0.) / np.diff(r**3, prepend=0.)
    weight = -np.diff(density, axis=-1, append=0.) * r**3
    assert np.allclose(weight.sum(axis=-1), mass[..., -1], atol=.1, rtol=1e-9)
    # Integrate in kpc, reporting solar masses per square parsec.
    return (weight / (1e6 * np.pi)) @ primitive(RADIAL_GRID[None, :] / r[:, None])


def area_mean(cumulative, low, high, stride=1):
    assert low.min() >= RADIAL_GRID[0] and high.max() <= RADIAL_GRID[-1]
    grid = np.log(RADIAL_GRID[::stride])
    values = cumulative[::stride]
    upper = np.interp(np.log(high), grid, values)
    lower = np.interp(np.log(low), grid, values)
    return (upper - lower) / (high*high - low*low)


def checks():
    lo, hi = EDGES[:-1], EDGES[1:]
    point = area_mean(table(np.array([1.]), np.array([1e12])), lo, hi)
    assert np.allclose(point, 2e6*np.log(hi/lo)/(np.pi*(hi*hi-lo*lo)), rtol=1e-10)
    # Quadrature of surface density and cylinder mass for an extended ball.
    a = 142.
    def integrand(r):
        z = np.sqrt(max(0., 1-(r/a)**2))
        return 2/r * (1-z**3 - 1.5*z*(r/a)**2)
    for inner, outer in zip(lo, hi):
        expected = quad(integrand, inner, outer, points=[a])[0]
        assert abs(primitive(outer/a)-primitive(inner/a)-expected) < 1e-9
    # Independent analytic Plummer projection, including the interpolation.
    r = np.geomspace(2., 7000., 801)
    m = 1e12*r**3 / (r*r+a*a)**1.5
    pred = area_mean(table(r,m),lo,hi)
    expected = 1e6 * np.diff(np.log(EDGES**2+a*a)+a*a/(EDGES**2+a*a))
    expected /= np.pi*(hi*hi-lo*lo)
    err = np.max(abs(pred/expected-1))
    assert err < .003
    return dict(max_plummer_relative_error=err)


def load_data():
    lens = dict(np.load(DATA/"lr_lenses.npz"))
    lens["log_b"] = np.log10(lens["Mgal"])
    lens["corrected"] = lens["log_b"]+.095+.15*lens["typ"]
    lens["patch"] = np.load(DATA/"cfg96_stack.npz")["patch"]
    lens["free"] = np.zeros(len(lens["z"]),bool)
    lens["free"][np.load(SLS1/"sls1_nb.npz")["I"]] = True
    assert len(lens["z"]) == 181477 and lens["free"].sum() == 40667
    sums = dict(np.load(DATA/"cfg116_perlens.npz"))
    old = np.load(DATA/"cfg110_perlens.npz")
    for key in ("WG","WW","NN"):
        sums[key] = sums[key+"n"]+sums[key+"f"]
        err = np.max(abs(sums[key]-old[key]))/np.max(abs(old[key]))
        assert err < 1e-9
    rotated = sums["WGrot"]
    assert np.allclose(rotated, sums["WX"][:len(rotated)],atol=1e-10)
    return lens,sums


def quadratic(residual,cov):
    if np.linalg.matrix_rank(cov) < len(residual):
        return None
    return float(residual @ np.linalg.solve(cov,residual))


def matched(lens,sums,mass,z,profiles,mode):
    scale = "log_b" if mode=="catalog" else "corrected"
    h70 = 67.4/70 if mode=="h674" else 1.
    log_mass = lens[scale]-2*np.log10(h70)
    use = (abs(log_mass-mass)<=.05) & (abs(lens["z"]-z)<=.05)
    if mode=="host_free":
        use &= lens["free"]
    info = dict(lenses=int(use.sum()))
    if not use.any():
        return info
    suffix = "f" if mode=="far" else ""
    w = sums["WW"+suffix][use]
    re = np.sqrt(G*MS*lens["Mgal"][use,None]/sums["gbar_edges"])/KPC
    coverage = 3000*np.cos(np.deg2rad(lens["dec"][use,None]))
    i, j = np.where((re[:,:-1] <= np.minimum(coverage,3000*h70)) & (w>0))
    if not len(i):
        return info
    hi, lo = re[i,j]/h70, re[i,j+1]/h70
    band = np.digitize(hi,[100.,300.,1000.],right=True)
    patch = lens["patch"][use][i]
    bins = 4*patch + band
    ww = w[i,j]
    def collect(a):
        return np.bincount(bins,weights=a,minlength=4*N_PATCH).reshape(N_PATCH,4)
    weights = collect(ww)
    keep = (weights>0).sum(0)>=2
    if not keep.any():
        return info
    weights = weights[:,keep]
    denom = weights.sum(0)
    def pairmean(x):
        return collect(ww*x)[:,keep].sum(0)/denom
    def observed(key):
        y = collect(sums[key][use][i,j]*SI_TO_ESD*h70)[:,keep]
        delete = (y.sum(0)-y)/(denom-weights)
        centered = delete-delete.mean(0)
        cov = (N_PATCH-1)/N_PATCH * (centered.T @ centered)
        return y.sum(0)/denom,cov
    data,cov = observed("WG"+suffix)
    prediction = {k:pairmean(area_mean(v,lo,hi)) for k,v in profiles.items()}
    prediction["interpolation"] = pairmean(area_mean(profiles["full"],lo,hi,4))
    bandids = np.flatnonzero(keep)
    info.update(bands=bandids,patches=(weights>0).sum(0),
                lens_source_pairs=collect(sums["NN"+suffix][use][i,j]).sum(0)[keep],
                active_lenses=len(np.unique(i)),mean_radius=pairmean(2*(hi**3-lo**3)/(3*(hi**2-lo**2))),
                mean_z=pairmean(lens["z"][use][i]),mean_log_mass=pairmean(log_mass[use][i]),
                early_fraction=pairmean(lens["typ"][use][i]),data=data,
                covariance=cov,errors=np.sqrt(np.diag(cov)),prediction=prediction)
    for name in ("full","material"):
        residual = data-prediction[name]
        inner = bandids < 2
        info[name] = dict(q=quadratic(residual,cov),
                          q_inner=quadratic(residual[inner],cov[np.ix_(inner,inner)]) if inner.any() else None)
    info["separation_squared"] = quadratic(prediction["full"]-prediction["material"],cov)
    if mode!="far":
        cross,cc = observed("WX")
        info["cross"] = dict(data=cross,errors=np.sqrt(np.diag(cc)),q=quadratic(cross,cc))
    return info


def official(lens):
    folder = DATA/"brouwer2021_rar"
    raw = np.loadtxt(folder/"Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")
    cov = (raw[:,4]/raw[:,6]).reshape(4,4,15,15)
    bins = np.digitize(lens["logM"],[8.5,10.3,10.6,10.8,11.])
    rows = []
    for i,mass in enumerate([10.14,10.57,10.78,10.96]):
        d = np.loadtxt(folder/f"Fig-3_Lensing-rotation-curves_Massbin-{i+1}.txt")
        assert np.allclose(d[:,0]*1e3, (EDGES[1:]+EDGES[:-1])/2,rtol=5e-5)
        assert np.allclose(np.sqrt(cov[i,i].diagonal()),d[:,3]/d[:,4],rtol=.02)
        rows.append(dict(mean_log=mass,proxy_z=np.median(lens["z"][bins==i+1]),
                         data=d[3:,1]/d[3:,4],cov=cov[i,i,3:,3:]))
    return rows


def compare_release(lens,sums):
    """Check June's local estimator on all four mass bins before subsetting."""
    folder = DATA/"brouwer2021_rar"
    raw = np.loadtxt(folder/"Fig-9_RAR-KiDS-isolated_Massbins_covmatrix.txt")
    cov = (raw[:,4]/raw[:,6]).reshape(4,4,15,15)
    bins = np.digitize(lens["logM"],[8.5,10.3,10.6,10.8,11.])
    edges = sums["gbar_edges"]
    assert np.all(np.sqrt(G*MS*lens["Mgal"]/edges[2])/KPC
                  <= 3000*np.cos(np.deg2rad(lens["dec"])))
    rows = []
    for i in range(4):
        d = np.loadtxt(folder/f"Fig-9_RAR-KiDS-isolated_Massbin-{i+1}.txt")
        assert np.allclose(d[:,0],(edges[1:]+edges[:-1])/2,rtol=5e-5,atol=0)
        use = bins==i+1
        observed = d[2:,1]/d[2:,4]
        local = SI_TO_ESD*sums["WG"][use,2:].sum(0)/sums["WW"][use,2:].sum(0)
        w = np.linalg.solve(cov[i,i,2:,2:], observed)
        rows.append(dict(lenses=int(use.sum()),official=observed,local=local,
                         local_relative_amplitude=float(w @ local/(w @ observed))))
    return rows


def compare(path):
    result = dict(checks=checks(),snapshots=[])
    lens,sums = load_data()
    published = official(lens)
    result["official_mass_bins"] = published
    result["release_comparison"] = compare_release(lens,sums)
    snap = dict(np.load(path))
    r = snap["r"]
    assert r[0]>0 and np.all(np.diff(r)>0) and r[-1] >= 4500.
    full = snap["mex"]+snap["mfield"]
    assert full.shape == (len(snap["name"]),len(r)) and np.isfinite(full).all()
    cut = r<=4500.
    coarse = np.unique(np.r_[np.arange(0,len(r),2),len(r)-1])
    predictions = dict(full=table(r,full),material=table(r,snap["mex"]),
                       short=table(r[cut], full[:,cut]), coarse=table(r[coarse],full[:,coarse]))
    result["checks"].update(cutoff_kpc=r[-1],short_kpc=r[cut][-1],nodes=len(r))
    print("name z compact_Msun lenses Q_full Q_inner Q_material Q_cross separation_squared "
          "official_bin Q_official",flush=True)
    for k,name in enumerate(snap["name"]):
        compact,z = snap["compact"][k],snap["z"][k]
        row = dict(name=str(name),compact=compact,z=z)
        result["snapshots"].append(row)
        if compact<=0:
            continue
        profiles = {key:v[k] for key,v in predictions.items()}
        lm = np.log10(compact)
        for mode in ("central","catalog","far","host_free","h674"):
            row[mode] = matched(lens,sums,lm,z,profiles,mode)
        i = np.argmin([abs(p["mean_log"]-lm) for p in published])
        p = published[i]
        diagnostic = dict(bin=int(i+1),delta_log_mass=lm-p["mean_log"],delta_proxy_z=z-p["proxy_z"])
        for label in ("full","material"):
            model = area_mean(profiles[label],EDGES[3:-1],EDGES[4:])
            diagnostic[label] = dict(esd=model,q=quadratic(p["data"]-model,p["cov"]))
        row["official"] = diagnostic
        score = row["central"]
        if "full" in score:
            values = [score["full"]["q"],score["full"]["q_inner"],score["material"]["q"],
                      score["cross"]["q"],score["separation_squared"],i+1,diagnostic["full"]["q"]]
            print(name,z,format(compact,".5g"),score["lenses"],
                  *(format(v,".4g") if v is not None else "NA" for v in values),flush=True)
        else:
            print(name,z,format(compact,".5g"),score["lenses"],"insufficient match",flush=True)
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshots",type=Path,default=HERE.parent/"production/snapshots.npz")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    data = compare(args.snapshots)
    with args.output.open("x") as stream:
        json.dump(data,stream,default=lambda a:a.tolist(),allow_nan=False)
