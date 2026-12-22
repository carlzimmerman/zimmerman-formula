"""NWT34 grid: kept share for one final mass.  usage: grid34.py M0 [rule] ; NWT34_MUTATE=1 reads v_k as v_k/3.
Writes cache/grid_{M0}_{rule}.npz: keep[kick, seed, z, radius], thrown-out profile."""
import sys, json, time
from lib34 import *
MUT = os.environ.get("NWT34_MUTATE", "0") == "1"
def kicks(rule="E"):
    k = [("K1", p, v) for p in MMINS for v in VKS]
    if rule != "N": k += [("K2", p, v) for p in ZKS for v in VKS] + [("K3", p, v) for p in TAUS for v in VKS]
    return k
def args_of(L, kind, par, v, rule, seed=0):
    v = v / 3 if MUT else v
    return kick_K1(L, v, par, rule, seed) if kind == "K1" else (kick_K2 if kind == "K2" else kick_K3)(L, v, par, rule, seed)
RB = np.logspace(1, math.log10(5000), 28)                             # kpc, bins of the thrown-out part (last edge 5 Mpc)
def thrown(L, run):
    """bits inside R200 today without a kick and outside with it: mass share, share beyond 5 Mpc, median distance, density profile."""
    R2 = L.rads[0][-1]; inn = L.ref["r"][0] < R2; r = run["r"][0].copy(); hit = run["tw"] >= 0
    if hit.any():
        aa = np.logspace(-2, 0, 400); I = np.array([quad(lambda x: 1 / (x ** 3 * H0 * float(E(1 / x - 1))), q, 1.)[0] for q in aa]); ah = a_of_t(run["tw"][hit]); r[hit] = np.where(r[hit] > R2, L.xw + run["uw"][hit] * ah * np.interp(ah, aa, I), r[hit])
    out = inn & (r > R2); m = L.m; tot = m[inn].sum(); h = np.histogram(r[out], RB, weights=m[out])[0]; o = np.argsort(r[out]); c = np.cumsum(m[out][o])
    med = float(np.interp(0.5 * c[-1], c, r[out][o])) if out.any() else 0.0
    return m[out].sum() / tot, m[out & (r > 5000)].sum() / tot, med, h / (4 / 3 * math.pi * np.diff(RB ** 3))
def main(M0, rule="E", N=5000, seeds=(1, 2), K=None, **kw):
    CAL = json.load(open(os.path.join(HERE, "cal34.json"))); c = CAL[f"{M0:.0e}"]; K = K or kicks(rule); keep = []; th = []; tp = []; ml = []; rads = []; ref = []
    for sd in seeds:
        L = Lump(M0, seed=sd, N=N, k0=c["k0"], p=c["p"], q=c["q"], **kw).prepare(); ml.append(L.Mlump); rads.append(L.rads); ref.append([[L.cum(L.ref["M"][o], r) for r in L.rads[o]] for o in range(3)]); a = []; b = []; d = []
        for kd, par, v in K:
            r = L.run(**args_of(L, kd, par, v, rule)); a.append(L.keep(r)); x = thrown(L, r); b.append(x[:3]); d.append(x[3])
        keep.append(a); th.append(b); tp.append(d)
    return dict(keep=np.array(keep).swapaxes(0, 1), thrown=np.array(th).mean(0), tprof=np.array(tp).mean(0), Mlump=np.mean(ml, 0), rads=np.mean(rads, 0), ref=np.mean(ref, 0), kicks=np.array([f"{a}|{b:g}|{v:g}" for a, b, v in K]), RB=RB)
if __name__ == "__main__":
    M0 = float(sys.argv[1]); rule = sys.argv[2] if len(sys.argv) > 2 else "E"; t = time.time(); d = main(M0, rule)
    np.savez(os.path.join(HERE, "cache", f"grid_{M0:.0e}_{rule}{'_MUTATE' if MUT else ''}.npz"), **d); print(f"{M0:.0e} {rule} {len(d['kicks'])} kicks {time.time()-t:.0f} s lump masses", ["%.2e" % x for x in d["Mlump"]], flush=True)
