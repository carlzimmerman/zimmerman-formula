"""LHL1B source C: DESI's companions by distance against UniverseMachine with (q, t). PLAN.md. python3 -B lhl1b_c.py (WFI10_STORE, WFI7_STORE, WFI4_DESI, WFI7_CAT are set here as in WFI18's env.sh). Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); cat = EXT + "/wfi10/ML/bgs-groups-dr1-v1.0.fits"
for k, v in dict(WFI10_STORE=EXT + "/wfi10", WFI7_STORE=EXT + "/wfi7", WFI4_DESI=cat, WFI7_CAT=cat, OMP_NUM_THREADS="1").items(): os.environ[k] = v
sys.path.insert(0, UP + "/WFI15_is_it_the_simulation"); from wfi15_box import *; from wfi15_box import _fit
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from lhl1b_s import qd, RAT
LG = []; CT = ((50, 120), (200, 400)); TG = np.array([-.5, 0., .4, .8, 1.2, 1.6, 2.]); QN = ("main", "one", "half"); f_ = lambda x: " ".join(f"{v:+.3f}" for v in np.atleast_1d(x))
def P_(s=""): print(s, flush=True); LG.append(s)
def cells(H): return np.array([[_fit(h, 1500) for h in c] for c in H])          # cut x class
def main():
    np.seterr(all="ignore"); o = dict(OPT["desi"], R1=500.); S9 = np.full((41, 2, 9), np.nan); n9 = np.zeros((2, 9), int); T, _ = F.skypairs("desi", o)
    for si, s in enumerate(SM):
        P = F.prep(T, s, o); k = P["k"]; R = T["R"][k]
        for ci, (a, b) in enumerate(CT): u = (R > a) & (R < b); H = np.bincount((P["blk"][P["I"][u]] * 3 + P["ib"][P["I"][u]]) * nb + P["b"][u], minlength=120 * nb).reshape(40, 3, nb).astype(float); t = H.sum(0); n9[ci, 3 * si:3 * si + 3] = t.sum(1); S9[0, ci, 3 * si:3 * si + 3] = [_fit(h, 1500) for h in t]; S9[1:, ci, 3 * si:3 * si + 3] = [[_fit(t[c] - H[j, c], 1500) for c in range(3)] for j in range(40)]
    sd = S9[:, 0] - S9[:, 1]
    B, g = catalogue("um", 1); den = grid("desi", o); up = g["up"]; i = np.flatnonzero(g["orph"] & (up >= 0)); D = g["P"][i] - g["P"][up[i]]; D -= 250 * np.round(D / 250); HK = 100 * np.sqrt(B["OM"] / B["A"] ** 3 + 1 - B["OM"]) * B["A"]; x = np.sqrt((D ** 2).sum(1)) * 1e3 / g["r"][up[i]]; lM = np.log10(g["m"][up[i]] / B["H"]); f = RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), lM) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], x) - 1, 0, 4)]; dV = np.zeros_like(g["V"]); dV[i] = (g["V"][i] - g["V"][up[i]] + HK * D) * (f - 1)[:, None]
    HU = {(q, t): np.zeros((2, 2, 27, 9, nb)) for q in QN for t in TG}; no = np.zeros((2, 9)); nt = np.zeros((2, 9))
    for dr in (1, 2):
        rg = np.random.default_rng(1000 + dr); TT = pairs(B, g, den, o, dr)
        for si, s in enumerate(SM):
            for ax, T in enumerate(TT):
                P = prep(T, s, o, F.see(T, s, o, rg)); k = P["k"]; I = T["I"][k]; gj, gi = T["J"][k], T["idh"][I]; orp = g["orph"][gj] | g["orph"][gi]; R = T["R"][k]; ch = dV[gj, ax] - dV[gi, ax]; ce = P["blk"][I] * 9 + 3 * si + P["ib"][I]
                for ci, (a, b) in enumerate(CT):
                    u = (R > a) & (R < b); no[ci] += np.bincount(ce[u] % 9, orp[u], 9); nt[ci] += np.bincount(ce[u] % 9, minlength=9)
                    for t in TG:
                        dv = T["dv"][k] + t * ch; z = u & (np.abs(dv) < 1500)
                        for q in QN: w = np.where(orp[z], qd(T["r3"][k][z], q), 1.); HU[q, t][dr - 1, ci] += np.bincount(ce[z] * nb + F.vb(dv[z]), w, 27 * 9 * nb).reshape(27, 9, nb)
    P_(f"pairs in DESI at 50-120: {n9[0].tolist()}; at 200-400: {n9[1].tolist()} (three classes for each of three shells)"); P_(f"share of UM's pairs with an orphan: 50-120 kpc {np.round(no[0] / nt[0], 2).tolist()}, 200-400 kpc {np.round(no[1] / nt[1], 2).tolist()}")
    good = np.isfinite(sd).all(0); P_(f"cells used: {good.sum()} of 9; DESI ln speed(50-120) - ln speed(200-400) by cell {f_(sd[0])}"); y = sd[:, good].mean(1); ey = np.sqrt(39 / 40 * ((y[1:] - y[1:].mean()) ** 2).sum()); sh = json.load(open(HERE + "/lhl1b_s.json"))["shape"]; P_(f"DESI mean {y[0]:+.3f} +- {ey:.3f}; shape term of gas and stars {sh:+.3f} +- 0.030; corrected {y[0] - sh:+.3f}")
    out = {}
    for q in QN:
        m = np.zeros(len(TG)); e = np.zeros(len(TG)); cs = []
        for ti, t in enumerate(TG):
            H = HU[q, t].sum(0); a = H.sum(1); full = cells(a); d = full[0] - full[1]; cs.append(d); m[ti] = d[good].mean(); j = np.array([(lambda z: (z[0] - z[1])[good].mean())(cells(a - H[:, r])) for r in range(27)]) if t in (0., .8) else None; e[ti] = np.sqrt(26 / 27 * ((j - j.mean()) ** 2).sum()) if j is not None else np.nan
        eU = np.nanmax(e); E = np.sqrt(ey ** 2 + eU ** 2 + .03 ** 2); c = np.polyfit(TG, m, 3); fine = np.arange(-3, 5, .001); mm = np.interp(fine, TG, m); lo = m[0] + (fine - TG[0]) * (m[1] - m[0]) / (TG[1] - TG[0]); hi = m[-1] + (fine - TG[-1]) * (m[-1] - m[-2]) / (TG[-1] - TG[-2]); mm = np.where(fine < TG[0], lo, np.where(fine > TG[-1], hi, mm)); at = lambda v: float(fine[np.abs(mm - v).argmin()]); v = y[0] - sh; t, t1, t2 = at(v), at(v - E), at(v + E); raw = at(y[0])
        P_(f"q {q:4s}: UM by t {dict(zip(TG.tolist(), np.round(m, 3).tolist()))}, error {eU:.3f}; t = {t:+.2f} ({t1:+.2f} to {t2:+.2f}), joint error of the number {E:.3f}; without the shape term {raw:+.2f}"); P_(f"        UM by cell at t 0 {f_(cs[1])}"); P_(f"        UM by cell at t 0.8 {f_(cs[3])}"); out[q] = dict(t=t, lo=t1, hi=t2, err=(t2 - t1) / 2, raw=raw)
    out["y"], out["ey"] = float(y[0]), float(ey); json.dump(out, open(HERE + "/lhl1b_c.json", "w"), indent=0); open(HERE + "/lhl1b_c.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__": main()
