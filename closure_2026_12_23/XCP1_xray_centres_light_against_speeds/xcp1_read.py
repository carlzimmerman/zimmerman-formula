"""XCP1 step 4 (FROZEN_CRITERIA.md, 6962841b32). python3 -B -W ignore xcp1_read.py zero -> zero.json, xcp1_zero.out (twins only); ... sky -> xcp1_sky.json, xcp1_sky.out (once)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import sys; MODE = sys.argv[1] if len(sys.argv) > 1 else ""; sys.argv = ["x"]; from xcp1_data import *; from concurrent.futures import ProcessPoolExecutor; from scipy.stats import chi2 as CH2
OP = dict(sm05=("0.05_40_0.12_1.0", "ut"), sm20=("0.2_40_0.12_1.0", "ut"), off0=("0.1_0_0.12_1.0", "ut"), off80=("0.1_80_0.12_1.0", "ut"), noise20=("0.1_40_0.2_1.0", "ut"), lost5=("0.1_40_0.12_0.5", "u"))
VR = {"light from 0.35 R200X": dict(lo=.35), "light to 1.0 R200X": dict(hi=1.), "concentration 0.30 dex": dict(sc=.3), "speeds inside 0.7 R200X": dict(rv=.7), "third source bins out": dict(src="vfar"), "surplus of sources corrected": dict(dil=True), "15 galaxies or more": dict(nmin=15)}
SL = {"no redshifts from colours": lambda S: S["win"] < 2000, "lighter half": lambda S: S["M"] < MED, "heavier half": lambda S: S["M"] >= MED, "redshift below 0.15": lambda S: S["z"] < .15, "redshift above 0.15": lambda S: S["z"] >= .15}; MED = 3.01e14; L_ = []
def say(s): P(s); L_.append(s)
def zj(a):
    nm, what = a; S = sky(); th = np.array(json.load(open(HERE + "/thin.json"))[nm]); full = dict(um="UniverseMachine", tng="TNG300")[nm]
    if what in OP: return a, solve(reduce(*(lambda C: (C, C["w"], C["grp"]))(box(nm, S, OP[what][0], MAIN)), MAIN), None, MAIN, e=E0(S))["lnS"]
    o = dict(MAIN, **VR.get(what, {})); S1 = sky(o) if what in VR else S; sel = SL[what](S) if what in SL else None; C = box(nm, S1, o=o, thin=th, sel=sel); return a, solve(reduce(C, C["w"], C["grp"], o), None, dict(o, dil=False), e=E0(S1, o))["lnS"]
def E0(S, o=MAIN): L = reduce(S, S["w"], S["grp"], o)["L"].sum(0); return np.sqrt(L[6]) / L[2]
def zero():
    S = sky(); json.dump({n: box(n, S)["thin"].tolist() for n in ("um", "tng")}, open(HERE + "/thin.json", "w")); J = [(n, w) for n in ("um", "tng") for w in ("main", *VR, *SL, *(k for k, v in OP.items() if n[0] in v[1]))]
    with ProcessPoolExecutor(4) as e: R = dict(e.map(zj, J))
    Z = {n: {w: float(v) for (m, w), v in R.items() if m == n} for n in ("um", "tng")}; json.dump(Z, open(HERE + "/zero.json", "w"), indent=1); [say(f"{w:32s} S0 UniverseMachine {np.exp(Z['um'][w]):.3f}   TNG300 {np.exp(Z['tng'][w]) if w in Z['tng'] else float('nan'):.3f}") for w in Z["um"]]; open(HERE + "/xcp1_zero.out", "w").write("\n".join(L_) + "\n")
def sj(a):
    part, what = a; o = dict(MAIN, **VR.get(what, {})); S = sky(o, part); w = S["w"] * (SL[what](S) if what in SL else 1.); r = reduce(S, w, S["grp"], o); b = jack(r, o); L = r["L"].sum(0); b.update(n=int((w > 0).sum()), gal=int(S["n"][w > 0].sum()), sur=((L[2] / L[4]) / (L[2, -2:].sum() / L[4, -2:].sum())).tolist(), H=r["H"].sum(0).tolist()); return a, {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in b.items()}
wof = lambda S: 2 / 3 * (S - 1) / (2 - S)
if __name__ == "__main__":
    if MODE == "zero": zero(); sys.exit()
    assert not os.path.exists(HERE + "/xcp1_sky.json"), "read once"; Z = json.load(open(HERE + "/zero.json")); FC = {n: json.load(open(HERE + f"/forecast_{n}.json")) for n in ("um", "tng")}; z0 = lambda w="main": .5 * (Z["um"][w] + Z["tng"][w])
    J = [("both", w) for w in ("main", *VR, *SL)] + [("kids", "main"), ("decade", "main")]
    with ProcessPoolExecutor(5) as e: R = dict(e.map(sj, J))
    json.dump({"|".join(k): v for k, v in R.items()}, open(HERE + "/xcp1_sky.json", "w")); b = R[("both", "main")]; y = b["lnS"] - z0(); bx = np.hypot((FC["um"]["err"] + FC["tng"]["err"]) / 2 / 2 ** .5, (Z["um"]["main"] - Z["tng"]["main"]) / 2); sh = {k: np.mean([Z[n][k] - Z[n]["main"] for n in ("um", "tng") if k in Z[n]]) for k in OP}; rm = np.sqrt(np.mean(np.array(list(sh.values())) ** 2)); cm = np.sqrt(bx ** 2 + .05 ** 2 + .07 ** 2 + rm ** 2); E = np.hypot(b["err"], cm)
    say(f"clusters {b['n']}, galaxies {b['gal']}; light rings {np.round(b['y'], 1).tolist()} +- {np.round(b['e'], 1).tolist()} (halo of the X-ray mass {np.round(TK, 1).tolist()}); surplus of sources {np.round(b['sur'], 2).tolist()}")
    say(f"light mass over X-ray mass: sky {b['M']:.3f} +- {b['M'] * b['errM']:.3f} (concentration {b['c']:.1f}, chi2 {b['x2']:.1f} of {b['nr']}); twins {FC['um']['M']:.3f} / {FC['tng']['M']:.3f}. Spread of speeds over V200X: sky {b['sp']:.3f} +- {b['sp'] * b['errsp']:.3f}; twins {FC['um']['sp']:.3f} / {FC['tng']['sp']:.3f}. Mixture {b['q'][1]:.2f}")
    say(f"S sky {np.exp(b['lnS']):.3f}; S0 {np.exp(Z['um']['main']):.3f} / {np.exp(Z['tng']['main']):.3f}; options " + ", ".join(f"{k} {v:+.3f}" for k, v in sh.items()) + f" (rms {rm:.3f}); common error {cm:.3f}"); say(f"ln S' = {y:+.3f} +- {b['err']:.3f} (chance) +- {cm:.3f} (common), E = {E:.3f}: {y / E:+.2f} errors; S' = {np.exp(y):.3f} +- {np.exp(y) * E:.3f}; w = {wof(np.exp(y)):+.3f}, from {wof(np.exp(y - E)):+.3f} to {wof(np.exp(y + E)):+.3f}")
    pt = {p: (R[(p, "main")]["lnS"] - z0(), R[(p, "main")]["err"]) for p in ("kids", "decade")}; [say(f"   {p} alone: {R[(p, 'main')]['n']} clusters, ln S' {v[0]:+.3f} +- {v[1]:.3f}; light over X-ray {R[(p, 'main')]['M']:.3f}, spread over V200X {R[(p, 'main')]['sp']:.3f}") for p, v in pt.items()]; same = pt["kids"][0] * pt["decade"][0] > 0
    def word(y, E): q = abs(y) / E; return "DIFFERENCE SEEN" if q >= 3 and same else "HINT" if q >= 2 else "NO DIFFERENCE" if E <= .12 else "CANNOT TELL"
    W0 = word(y, E); VW = {}
    for w in (*VR, *SL): v = R[("both", w)]; t = v["lnS"] - z0(w); e_ = np.hypot(v["err"], cm); VW[w] = word(t, e_); say(f"   {w}: {v['n']} clusters, ln S' {t:+.3f} +- {v['err']:.3f}, S0 {np.exp(z0(w)):.3f} -> {VW[w]}")
    for n in ("um", "tng"): t = b["lnS"] - Z[n]["main"]; VW[n] = word(t, E); say(f"   {n} alone as zero point: ln S' {t:+.3f} -> {VW[n]}")
    xc = float(((np.array(b["cross"]) / b["e"]) ** 2).sum()); p1 = CH2.sf(xc, 10); u = USE(MAIN); rr = float(np.sqrt(np.mean((np.array(b["rnd"]) / b["e"])[u] ** 2))); p3 = CH2.sf(b["x2"], b["nr"] - 1); d4 = (pt["kids"][0] - pt["decade"][0]) / np.hypot(pt["kids"][1], pt["decade"][1]); C = [p1 > .01, rr < 1 / 3, p3 > .001, abs(d4) < 2.5]; say(f"checks: 1 cross chi2 {xc:.1f} of 10, p {p1:.3f} {C[0]}; 2 random points {rr:.2f} of the error {C[1]}; 3 light fit p {p3:.3f} {C[2]}; 4 KiDS less DECADE {d4:+.2f} errors {C[3]}")
    W1 = W0 if all(C[:3]) else "CANNOT TELL"; G = "GONE" if W1 == "NO DIFFERENCE" and y < .15 else "STAYS" if y >= .25 and y >= 2 * E else "OPEN"; say(f"WORD: {W1}{', FRAGILE' if set(VW.values()) != {W0} or not C[3] else ', not fragile'}; PRH1's gap: {G}"); open(HERE + "/xcp1_sky.out", "w").write("\n".join(L_) + "\n")
