"""WFI15 step 2: the light bent round every variant's lone hosts, with WFI7's halo profile, neighbours and rings; Simba's gas effect; sigma_8 by an analytic mass function.
python3 -W ignore -B wfi15_light.py around | tables | gas | cosmo | simba      (folders as in wfi15_box.py)
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import glob, json, pickle
from wfi15_box import *
sys.path.insert(0, os.path.join(LN, "SBL1_simba_by_light"))
import wfi7_sim as W7
SBC = os.path.join(LN, "SBL1_simba_by_light", "cache"); IN, NR, RM, ring = W.IN, W.NR, W.RM, W.ring; NM = ("kids", "new"); hb = lambda lm, i: np.clip(((lm - W.EB[i]) / .05 + 1e-6).astype(int), 0, 39)
def variants(): return sorted(p[2:-4] for p in map(os.path.basename, glob.glob(os.path.join(OUT, "v_*.npz"))) if "part" not in p)
def around():
    """light of the surroundings of every galaxy that is a lone host in any variant, one line of sight at a time; and of its own halo per unit star-less mass, also with mass or concentration 1.1 times"""
    B, g = catalogue("um", 1); K = W7.kernel(2.6); _, h = W7.base(); n = len(g["m"]); p = os.path.join(OUT, "around.npz"); old = dict(np.load(p)) if os.path.exists(p) else None; key = []
    for v in variants():
        if v.startswith("simba"): continue
        z = np.load(os.path.join(OUT, f"v_{v}.npz")); key += [z[f"h{i}"].astype("i8") * 3 + z[f"x{i}"] for i in range(3)]
    key = np.unique(np.concatenate(key)); new = key if old is None else np.setdiff1d(key, old["key"]); print(f"hosts by line of sight {len(key):,}, new {len(new):,}", flush=True)
    if not len(new): return
    T = cKDTree(h[:, :3] % 250., boxsize=250.); t0 = time.time(); o = []; gg = dict(pos=np.c_[g["P"], g["V"]], m=g["m"], r=g["r"], v=g["v"])
    for a in range(0, len(new), 6000):
        k = new[a:a + 6000]; H, ax = k // 3, k % 3; up = np.where(g["up"][H] >= 0, g["up"][H], H); hid = T.query(g["P"][up] % 250.)[1]; sat = ~g["cen"][H] & (g["up"][H] >= 0); r_ = np.zeros((len(k), NR), "f4")
        for x in range(3):
            q = ax == x
            if q.any(): _, b, s = W7.light(K, gg, h, H[q], x, np.zeros(q.sum()), sat[q], hid[q]); r_[q] = ring(b + s)
        o.append(r_)
        if a // 6000 % 10 == 0: print(f"   {a:,} {time.time() - t0:.0f} s", flush=True)
    o = np.concatenate(o); key, A_ = (new, o) if old is None else (np.r_[old["key"], new], np.concatenate([old["A"], o])); s = np.argsort(key); np.savez(p + ".part.npz", key=key[s], A=A_[s]); os.replace(p + ".part.npz", p)
def owntab():
    """ring light of each galaxy's own halo (all its mass in the profile), for the galaxies in around.npz: as it is, mass 1.1 times, concentration 1.1 times"""
    B, g = catalogue("um", 1); K = W7.kernel(2.6); key = np.load(os.path.join(OUT, "around.npz"))["key"]; u = np.unique(key // 3); m, r = g["m"][u] / .7, g["r"][u] * B["A"] / .7; c = K.conc(m, r, g["v"][u]); y = np.zeros(len(u)); return u, m, *[ring(K(m * a, r * a ** (1 / 3), np.clip(c * b, 2.5, 44.9), y)) for a, b in ((1., 1.), (1.1, 1.), (1., 1.1))]
PT = ring(1 / np.pi / RM[None] ** 2 / 1e6)[0]
def hosts_light(z, tb, on=None, kind=0):
    """per class: [host, ring] light, star-mass bin, halo mass, central"""
    u, m, *own = tb["own"]; o = []
    for i in range(3):
        h, x, lm = z[f"h{i}"].astype("i8"), z[f"x{i}"], z[f"l{i}"].astype(float); j = np.searchsorted(u, h); w = np.searchsorted(tb["key"], h * 3 + x); assert (tb["key"][w] == h * 3 + x).all(); a = tb["A"][w]; ms = 10 ** lm; f = np.maximum(m[j] - ms, .5 * m[j]) / m[j]; o.append(dict(T=own[kind][j] * f[:, None] + ms[:, None] * PT + a * (1.1 if kind == 1 else 1.), b=hb(lm, i), M=m[j], h=h, own=own[kind][j] * f[:, None] + ms[:, None] * PT))
    return o
def wts(b, hs, on=None): m = np.ones(len(b)) if on is None else on; hm = np.bincount(b, m, 40); return m * np.where(hm > 0, hs / np.maximum(hm, 1e-9), 0.)[b]
def amp(Y, T, e, rg=slice(0, IN)): w = 1 / np.asarray(e)[rg] ** 2; return float((w * np.asarray(Y)[rg] * np.asarray(T)[rg]).sum() / (w * np.asarray(T)[rg] ** 2).sum())
def sky(): return {n: json.load(open(os.path.join(LN, "WFI7_equal_mass_by_light", f"wfi7_{n}_real.json"))) for n in NM}, dict(np.load(os.path.join(SBC, "hist.npz")))
def tables():
    """amplitude of every variant's light over UM's own (WFI7's rings), by sky and class; mean halo mass and satellites of the lenses"""
    J, hist = sky(); B, g = catalogue("um", 1); Z = np.load(os.path.join(OUT, "around.npz")); tb = dict(key=Z["key"], A=Z["A"], own=owntab()); res = {}
    for v in variants():
        if v.startswith("simba"): continue
        z = np.load(os.path.join(OUT, f"v_{v}.npz")); r = {}
        for kind in (0, 1, 2):
            H = hosts_light(z, tb, kind=kind)
            for n in NM:
                out = []
                for i in range(3):
                    w = wts(H[i]["b"], hist[f"{n}{i}all"]); d = J[n]["rings"][f"{i}all"]; T = (w[:, None] * H[i]["T"]).sum(0) / w.sum(); ce = g["cen"][H[i]["h"]]; out.append([amp(T, d["T"], d["e"]), np.average(np.log10(H[i]["M"][ce]), weights=w[ce]), np.log10(np.average(H[i]["M"], weights=w)), np.average(~ce, weights=w), len(w), amp((w[:, None] * H[i]["own"]).sum(0) / w.sum(), d["T"], d["e"])])
                r[f"{n}{kind}"] = np.array(out)
        res[v] = r; print(v, "light over UM, KiDS weights", np.round(r["kids0"][:, 0], 3), "| mean log M", np.round(r["kids0"][:, 1], 2), "| own halo's part", np.round(r["kids0"][:, 5], 2), flush=True)
    pickle.dump(res, open(os.path.join(OUT, "light.pkl"), "wb"), 4)
def gas():
    """Simba's halos over UM's at equal rank in number: light of the halo and its stars in the rings that count, and mass inside r; by UM halo mass. rows: log M (H0 70), light factor by ring 1 to 7, mean; mass factor at 60, 100, 150, 200, 300 kpc; shares of ordinary matter"""
    import h5py; K = W7.kernel(2.6); _, h = W7.base(); B, g = catalogue("um", 1); Z = np.load(os.path.join(SBC, "simba.npz")); VU, VS = (250 / .7) ** 3, (100 / .7) ** 3
    c = g["cen"]; mu, ru, vu, su = g["m"][c] / .7, g["r"][c] * UMB["A"] / .7, g["v"][c], np.maximum(10 ** g["x"][c], 1.); k = np.argsort(-mu)[:120000]; mu, ru, vu, su = mu[k], ru[k], vu[k], su[k]; cu = K.conc(mu, ru, vu)
    ms = np.zeros(len(Z["M"])); q = np.flatnonzero(Z["cen"] & (Z["hid"] >= 0)); ms[Z["hid"][q]] = Z["ms"][q]; F_ = SIB["H"] / .7; Ms, Rs, cs, rel = Z["M"] * F_, Z["R"] * F_, Z["c"], Z["cp"]; k = np.argsort(-Ms)[:int(120000 * VS / VU)]; hp = Z["hpos"][k]; Ms, Rs, cs, ms, rel, Mr, Rr = Ms[k], Rs[k], cs[k], ms[k] * F_, rel[k], Z["Mp"][k] * F_, Z["Rp"][k] * F_
    own = lambda M, R, cc, s: ring(K(np.maximum(M - s, .5 * M), R, np.clip(cc, 2.5, 44.9), np.zeros(len(M)))) + s[:, None] * PT
    x = np.geomspace(1e-3, 60, 4000)
    def inside(M, R, cc, s, r):
        t = 2.6 * cc; y = x[None] ; o = np.empty(len(M))
        for a in range(0, len(M), 2000): j = slice(a, a + 2000); tt = t[j][:, None]; f = y / (1 + y) ** 2 * (tt * tt / (tt * tt + y * y)) ** 2; m = np.cumsum(.5 * (f[:, 1:] + f[:, :-1]) * np.diff(x), 1); m = np.c_[np.zeros(len(m)), m]; rs = (R / cc)[j]; I = lambda z: np.array([np.interp(zz, x, mm) for zz, mm in zip(z, m)]); o[j] = np.maximum(M - s, .5 * M)[j] * I(r / rs) / I(cc[j]) + s[j]
        return o
    TU, TS = own(mu, ru, cu, su), own(Ms, Rs, cs, ms); RR = (60, 100, 150, 200, 300); IU, IS = (np.array([inside(*a, r) for r in RR]).T for a in ((mu, ru, cu, su), (Ms, Rs, cs, ms))); tab = []; W8 = np.arange(IN)
    TR = own(Mr, Rr, rel, ms); print("log M(UM) | Simba over UM at equal rank: virial mass, light by ring 60..300, mean | mass inside 60 100 150 200 300 | light if Simba's halos had the published concentrations | box noise of the mean light")
    for lM in np.arange(12.0, 14.01, .2):
        a, b = (int(np.searchsorted(-mu, -10 ** (lM + s))) for s in (.1, -.1)); sa, sb = int(round(a * VS / VU)), int(round(b * VS / VU)); lt = TS[sa:sb].mean(0) / TU[a:b].mean(0); im = IS[sa:sb].mean(0) / IU[a:b].mean(0); lr = TR[sa:sb].mean(0) / TU[a:b].mean(0); room = (np.clip(hp / 50, 0, 1.999).astype(int) @ [4, 2, 1]); jk = []
        for t in range(8):
            qq = np.flatnonzero(room != t); f = 7 / 8; jk.append((TS[qq[int(round(sa * f)):int(round(sb * f))]].mean(0) / TU[a:b].mean(0))[:IN].mean())
        e = np.sqrt(7 / 8 * ((np.array(jk) - np.mean(jk)) ** 2).sum()); tab.append(np.r_[lM, lt[:IN], lt[:IN].mean(), im, e]); print(f"{lM:.1f} | {Ms[sa:sb].mean() / mu[a:b].mean():.3f} | " + " ".join(f"{v:.2f}" for v in lt[:IN]) + f" | {lt[:IN].mean():.3f} | " + " ".join(f"{v:.2f}" for v in im) + f" | {lr[:IN].mean():.3f} | {e:.3f} | halos {b - a} {sb - sa}")
    np.save(os.path.join(OUT, "gas.npy"), np.array(tab))
    f = h5py.File(os.path.join(W.EXT, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r")["halo_data"]; tot, gs, st, m2 = (f["dicts/" + k_][:].astype(float) for k_ in ("masses.total", "masses.gas", "masses.stellar", "virial_quantities.m200c"))
    for lo in np.arange(12., 14., .3): k = (m2 > 10 ** lo) & (m2 < 10 ** (lo + .3)); print(f"Simba halos of log M200c {lo:.1f} to {lo + .3:.1f}: {k.sum()}; gas {np.mean(gs[k] / tot[k]):.3f}, stars {np.mean(st[k] / tot[k]):.3f} of all matter in the group; cosmic share of ordinary matter 0.16")
def cosmo():
    """halo mass at fixed number of halos for another sigma_8 (Tinker et al. 2008 as coded in colossus), and what follows for light, pull and numbers"""
    from colossus.cosmology import cosmology as Q; from colossus.lss import mass_function as mf; M = np.geomspace(1e10, 1e16, 1200); z = UMB["A"] ** -1 - 1; o = {}
    def cum(s8, om=.307, h=.678, ob=.048, ns=.96, zz=z): Q.setCosmology(f"x{s8}{om}{h}", dict(flat=True, H0=100 * h, Om0=om, Ob0=ob, sigma8=s8, ns=ns)); f = mf.massFunction(M, zz, q_out="dndlnM", mdef="vir", model="tinker08"); lm = np.log(M); I = np.r_[np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(lm))[::-1])[::-1], 0]; return I * h ** 3, M / h
    N0, M0 = cum(.823)
    for lab, a in (("sigma_8 0.77", dict(s8=.77)), ("sigma_8 0.803", dict(s8=.803)), ("sigma_8 0.811", dict(s8=.811)), ("Simba's box, 0.82, matter 0.30, h 0.68", dict(s8=.82, om=.3, h=.68, zz=.192, ns=.97))):
        N, M1 = cum(**a); m = 10 ** np.array([11.5, 12., 12.3, 12.7, 13.3, 14.]); n = np.exp(np.interp(np.log(m), np.log(M0[:-1]), np.log(N0[:-1]))); mm = np.exp(np.interp(-np.log(n), -np.log(N[:-1]), np.log(M1[:-1]))); o[lab] = (mm / m).tolist(); print(f"{lab}: mass at fixed number over the box's at log M 11.5 12 12.3 12.7 13.3 14: " + " ".join(f"{v:.3f}" for v in mm / m), flush=True)
    json.dump(o, open(os.path.join(OUT, "cosmo.json"), "w"))
def simba():
    """light of Simba's lone hosts over UM's, N and S, with 27 rooms left out in turn (SBL1's own class, read only)"""
    import sbl1; J, hist = sky(); out = {}
    for lab in "NS":
        Q_ = sbl1.Simba(lab); pos = np.load(os.path.join(SBC, "simba.npz"))["pos"]
        for n in NM:
            t = np.zeros((28, 3))
            for i in range(3):
                x = Q_.C[i]; rm = np.clip((pos[x["id"]] / (100 / 3)).astype(int), 0, 2) @ np.array([1, 3, 9]); d = J[n]["rings"][f"{i}all"]
                for j in range(-1, 27): t[j + 1, i] = amp(Q_.T(i, hist[f"{n}{i}all"], (rm != j).astype(float) if j >= 0 else 1.)[0], d["T"], d["e"])
            out[lab + n] = t; print(lab, n, "light over UM's", np.round(t[0], 3), "+-", np.round(np.sqrt(26 / 27 * ((t[1:] - t[1:].mean(0)) ** 2).sum(0)), 3), flush=True)
    np.savez(os.path.join(OUT, "simba_light.npz"), **out)
if __name__ == "__main__": np.seterr(all="ignore"); [dict(around=around, tables=tables, gas=gas, cosmo=cosmo, simba=simba)[m]() for m in sys.argv[1:]]
