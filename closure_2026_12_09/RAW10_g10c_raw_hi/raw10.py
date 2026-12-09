#!/usr/bin/env python3
"""RAW10: G10c rebuilt from raw ALFALFA spectra and raw DR10 images with our own steps (FROZEN_CRITERIA.md).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.

  nice -n 15 python3 -I -B raw10.py           (from this folder; reads raw/, writes raw10.out, raw10.json, raw10_table.csv)

Order: measure every object (cached in raw10_meas.json) -> K0 twin -> K1/K2 planted law / Newton (sets central K) ->
K3 SI by hand -> symmetry (SPARC) -> HUD real read per footing -> AGC 114905 optical."""
import os, sys, json, math, csv, re
import numpy as np
from scipy import ndimage as ndi
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import raw10_measure as M
from astropy.coordinates import SkyCoord
import astropy.units as u

RAW = os.path.join(HERE, "raw"); DATA = os.path.join(REPO, "real_research", "data")
FOOTS = dict(canonical=9.3603e-11, alt=1.1312e-10)
G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
OUT = []; RES = dict(lane="RAW10", departures=["D1: fill_masked keeps a cusp's own pixels when an annulus has < 6 unmasked pixels (planted smoke test, before any real read)"])
def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def nu(y): y = np.maximum(y, 1e-30); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def tag(o): return o["name"].replace(" ", "_")


S = json.load(open(os.path.join(HERE, "samples.json")))
# ---------------------------------------------------------------- measure (cached)
MP = os.path.join(HERE, "raw10_meas.json")
MEAS = json.load(open(MP)) if os.path.exists(MP) else {}
for o in S:
    t = tag(o)
    if t in MEAS: continue
    m = dict(name=o["name"], kind=o["kind"])
    sp = os.path.join(RAW, "ned_alfalfa", t + ".fits.gz"); cu = os.path.join(RAW, "legacy_dr10", t + ".fits")
    ps = os.path.join(RAW, "legacy_dr10", "psf", t + ".fits"); du = os.path.join(RAW, "irsa_dust", t + ".xml")
    if os.path.exists(sp):
        v, f = M.read_spec(sp); m["spec"] = M.measure_spec(v, f, o["cz"])
    else: m["spec"] = dict(ok=False, why="no spectrum")
    if os.path.exists(ps) and open(ps, "rb").read(6) != b"SIMPLE":
        m["img"] = dict(ok=False, why="no DR10 PSF (no CCDs overlapping)")
    elif os.path.exists(cu) and os.path.exists(ps):
        try:
            img, iv, mb = M.read_cutout(cu)
        except IndexError:                                   # D3: cutout without invvar / maskbits HDUs = no coverage
            img = np.full((3, 2, 2), np.nan); iv = np.zeros((3, 2, 2)); mb = np.zeros((2, 2), np.int64)
        pix = o.get("pixscale", 0.262)
        rg = o["r_guess_arcsec"] / pix; s2 = M.psf_sigma2(ps, pix)
        if not np.isfinite(img).all() or (iv > 0).mean() < 0.5:
            m["img"] = dict(ok=False, why="no DR10 coverage")
        else:
            im, mask, var, nr = M.prepare(img, iv, mb, rg)
            m["img"] = M.measure_image(im, mask, var, rg, s2); m["img"]["pix"] = pix; m["img"]["s2psf"] = s2
    else: m["img"] = dict(ok=False, why="no cutout")
    m["ebv"] = M.read_ebv(du) if os.path.exists(du) else float("nan")
    MEAS[t] = m; json.dump(MEAS, open(MP, "w"), indent=0)
    print("measured", o["name"], m["spec"].get("ok"), m["img"].get("ok"), flush=True)

# ---------------------------------------------------------------- physical quantities per object (our steps S3-S4)
LD, BD, VD = 264.021, 48.253, 369.82
def vcmb(ra, dec, vh):
    g = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic; l, b = math.radians(g.l.deg), math.radians(g.b.deg)
    return vh + VD * (math.sin(b) * math.sin(math.radians(BD)) + math.cos(b) * math.cos(math.radians(BD)) * math.cos(l - math.radians(LD)))


def physical(o, m, H0=70.0, ml=1.0):
    s, im = m["spec"], m["img"]
    D = vcmb(o["ra"], o["dec"], s["cen"]) / H0                         # Mpc
    E = m["ebv"]; mg = 22.5 - 2.5 * math.log10(im["fg"]) - 3.214 * E; mr = 22.5 - 2.5 * math.log10(im["fr"]) - 2.165 * E
    Mr = mr - 5 * math.log10(D * 1e5); Lr = 10 ** (-0.4 * (Mr - 4.65))
    Mst = 0.77 * Lr * ml; Mgas = 1.33 * 2.356e5 * D * D * s["S"]
    ah_kpc = im["ah_px"] * im["pix"] / 206265 * D * 1e3
    return dict(D=D, Mb=Mst + Mgas, Mst=Mst, Mgas=Mgas, R=3 * ah_kpc, gr=mg - mr, W50=s["W50"], q=im["q"], sq=im["sq"])


def incl(q, q0):
    q = np.asarray(q, float); c2 = (q ** 2 - q0 ** 2) / (1 - q0 ** 2)
    i = np.degrees(np.arccos(np.sqrt(np.clip(c2, 0, 1))))
    return np.maximum(i, 10.0)


def delta(W50, q, Mb, Rkpc, a0, q0=0.30, K=1.0, law=True):
    i = incl(q, q0); V = K * np.asarray(W50) / (2 * np.sin(np.radians(i))) * 1e3
    R = np.asarray(Rkpc) * KPC; go = V * V / R; gN = G * np.asarray(Mb) * MSUN / R ** 2
    return np.log10(go / (gN * (nu(gN / a0) if law else 1.0)))


def boot(rows, a0, q0=0.30, K=1.0, ndraw=4000, seed=20261209, law=True):
    W = np.array([r["W50"] for r in rows]); q = np.array([r["q"] for r in rows]); sq = np.array([r["sq"] for r in rows])
    Mb = np.array([r["Mb"] for r in rows]); R = np.array([r["R"] for r in rows])
    d0 = delta(W, q, Mb, R, a0, q0, K, law); med = float(np.median(d0))
    rng = np.random.default_rng(seed); n = len(rows)
    idx = rng.integers(0, n, (ndraw, n)); qd = np.clip(q[idx] + sq[idx] * rng.standard_normal((ndraw, n)), 0.05, 1.0)
    dd = delta(W[idx], qd, Mb[idx], R[idx], a0, q0, K, law); bm = np.median(dd, axis=1)
    return med, float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5)), d0


def word(lo_hi):
    return "REACHES THE LINE" if lo_hi >= -0.10 else "STANDS"


OBJ = {tag(o): o for o in S}
def usable(kind):
    out, drop = [], {}
    for t, m in MEAS.items():
        if m["kind"] != kind: continue
        why = None
        if not m["spec"].get("ok"): why = "spec:" + m["spec"].get("why", "")
        elif not m["img"].get("ok"): why = "img:" + m["img"].get("why", "")
        elif not np.isfinite(m["ebv"]): why = "dust"
        if why: drop[t] = why; continue
        out.append(t)
    return out, drop


P("RAW10. G10c from raw ALFALFA spectra + raw DR10 images, our own steps. kappa = 1/2 and 5.41 FITTED; footings never pooled.")
P("Departures: " + "; ".join(RES["departures"]))
hud_t, hud_drop = usable("hud"); sp_t, sp_drop = usable("sparc")
P(f"\nUsable: HUD {len(hud_t)} of 105 (dropped {len(hud_drop)}: {dict(sorted(hud_drop.items()))}); SPARC symmetry {len(sp_t)} of {sum(o['kind']=='sparc' for o in S)} (dropped {sp_drop})")
nfr = [t for t in hud_t if not MEAS[t]["img"]["inframe"]]
P(f"HUD frames where 4 a_h exceeds 0.85 of the half-frame (reported, not dropped): {len(nfr)}")
RES["usable"] = dict(hud=len(hud_t), hud_drop=hud_drop, sparc=len(sp_t), sparc_drop=sp_drop, hud_not_inframe=nfr)

# ---------------------------------------------------------------- K0 twin with Leisman's values
def vtab(p):
    hdr = None; rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip(): continue
        q = [x.strip() for x in l.rstrip("\n").split("\t")]
        if hdr is None: hdr = q; continue
        if q[0] and set(q[0]) <= set("-"): continue
        if len(q) == len(hdr): rows.append(dict(zip(hdr, q)))
    return rows
LEIS = {"AGC_" + r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")) if r["AGC"].isdigit()}
tw = []
for t in [tag(o) for o in S if o["kind"] == "hud"]:
    L = LEIS[t]; W, lhi, rh, Mg, Ag = (float(L[k]) for k in ("W50", "logMHI", "rh", "gMAG", "Ag"))
    Mb = 0.77 * 10 ** (-0.4 * (Mg - Ag - 0.35 - 4.65)) + 1.33 * 10 ** lhi
    q60 = math.sqrt(0.09 + 0.91 * math.cos(math.radians(60)) ** 2)        # i 60 at q0 0.30
    tw.append(float(delta(W, q60, Mb, 3 * rh, FOOTS["canonical"])))
k0 = float(np.median(tw)); k0ok = abs(k0 + 0.6982) <= 0.002
P(f"\nK0 twin (Leisman values, i 60): median {k0:+.4f} vs UDP1 -0.6982 -> {'PASS' if k0ok else 'FAIL'}")
RES["K0"] = dict(median=k0, ok=k0ok)

# ---------------------------------------------------------------- K1 / K2 planted law and Newton
rng = np.random.default_rng(20261209)
pick = sorted(rng.choice(hud_t, size=min(30, len(hud_t)), replace=False).tolist())
plant = {"law": [], "newton": []}; qerr = []; Kc = []
for t in pick:
    o, m = OBJ[t], MEAS[t]; ph = physical(o, m)
    cu = os.path.join(RAW, "legacy_dr10", t + ".fits"); ps = os.path.join(RAW, "legacy_dr10", "psf", t + ".fits")
    img, iv, mb = M.read_cutout(cu); pix = m["img"]["pix"]; s2 = m["img"]["s2psf"]
    sp = os.path.join(RAW, "ned_alfalfa", t + ".fits.gz"); v, f = M.read_spec(sp)
    ci = rng.uniform(0, 1); i_t = max(math.degrees(math.acos(ci)), 10.0)
    q_t = math.sqrt(0.09 + 0.91 * ci * ci); pa = rng.uniform(0, math.pi)
    # image: exponential disc, own a_h and fluxes, PSF-convolved, in a noise frame from the cutout's own invvar (D2)
    N = img.shape[1]; c = (N - 1) / 2; r = M.ell_r((N, N), c, c, q_t, pa); h = m["img"]["ah_px"] / 1.678
    prof = np.exp(-r / h); prof /= prof.sum(); sig = np.where(iv > 0, 1 / np.sqrt(np.where(iv > 0, iv, 1)), 0)
    fl = (m["img"]["fg"], m["img"]["fr"], m["img"]["fr"])
    mock = np.array([ndi.gaussian_filter(prof * F, math.sqrt(s2)) for F in fl]) + rng.standard_normal(img.shape) * sig
    im, mask, var, _ = M.prepare(mock, iv, np.zeros_like(mb), m["img"]["ah_px"])
    mi = M.measure_image(im, mask, var, m["img"]["ah_px"], s2)
    if not mi.get("ok"): P(f"  K1 image measurement failed on {t}: {mi.get('why')}"); continue
    qerr.append(abs(mi["q"] - q_t))
    R = ph["R"] * KPC; gN = G * ph["Mb"] * MSUN / R ** 2
    for kind in ("law", "newton"):
        Vf = math.sqrt((gN * (float(nu(gN / FOOTS["canonical"])) if kind == "law" else 1.0)) * R) / 1e3
        spec = M.mock_profile(v, m["spec"]["cen"], Vf * math.sin(math.radians(i_t)), S=m["spec"]["S"]) + rng.standard_normal(len(v)) * m["spec"]["rms"]
        ms = M.measure_spec(v, spec, m["spec"]["cen"])
        if not ms.get("ok"): continue
        if kind == "law": Kc.append(2 * Vf * math.sin(math.radians(i_t)) / ms["W50"])
        plant[kind].append(dict(W50=ms["W50"], q=mi["q"], sq=mi["sq"], Mb=ph["Mb"], R=ph["R"]))
Kcal = float(np.median(Kc)); Kcen = Kcal if abs(Kcal - 1.0) > 0.03 else 1.0
P(f"\nK1 planted ({len(plant['law'])} law / {len(plant['newton'])} Newton of {len(pick)}): calibrated K = {Kcal:.3f} -> central K = {Kcen:.3f}"
  f" (rule: replaces 1.00 only if |K - 1| > 0.03); q recovery median |dq| = {np.median(qerr):.3f} (pass <= 0.07)")
K1 = {}; okk = np.median(qerr) <= 0.07
for f, a0 in FOOTS.items():
    lw = boot(plant["law"], a0, K=Kcen)[:3]; nw = boot(plant["newton"], a0, K=Kcen)[:3]
    # planting used the canonical a0; on alt the planted-law median is read only as the grader check
    pl_ok = (abs(lw[0]) <= 0.05 and lw[1] <= 0 <= lw[2]) if f == "canonical" else True
    K1[f] = dict(law=lw, newton=nw, law_ok=pl_ok, law_word=word(lw[2]), newton_word=word(nw[2]))
    P(f"[{f}] planted law {lw[0]:+.3f} [{lw[1]:+.3f}, {lw[2]:+.3f}] -> {word(lw[2])}; planted Newton {nw[0]:+.3f} [{nw[1]:+.3f}, {nw[2]:+.3f}] -> {word(nw[2])}")
k1ok = okk and K1["canonical"]["law_ok"]
k2ok = all(K1[f]["newton_word"] == "STANDS" for f in FOOTS) and K1["canonical"]["law_word"] == "REACHES THE LINE"
P(f"K1 {'PASS' if k1ok else 'FAIL'}; K2 mutant (Newton must STAND, law must REACH) {'PASS' if k2ok else 'FAIL'}")
RES["K1"] = dict(K_cal=Kcal, K_central=Kcen, q_err_median=float(np.median(qerr)), n=len(plant["law"]), rows=K1, ok=bool(k1ok))
RES["K2"] = dict(ok=bool(k2ok))

# ---------------------------------------------------------------- K3 SI by hand (first usable HUD)
t = hud_t[0]; ph = physical(OBJ[t], MEAS[t])
i3 = math.degrees(math.acos(math.sqrt(max((ph["q"] ** 2 - 0.09) / 0.91, 0)))); i3 = max(i3, 10)
V3 = Kcen * ph["W50"] / (2 * math.sin(math.radians(i3))) * 1000; R3 = ph["R"] * 3.0857e19
g3 = V3 ** 2 / R3; gn3 = 6.674e-11 * ph["Mb"] * 1.989e30 / R3 ** 2
d3 = math.log10(g3 / (gn3 * (0.5 + math.sqrt(0.25 + 9.3603e-11 / gn3))))
dm = float(delta(ph["W50"], ph["q"], ph["Mb"], ph["R"], FOOTS["canonical"], K=Kcen))
P(f"\nK3 SI by hand ({t}): {d3:+.5f} vs module {dm:+.5f} -> {'PASS' if abs(d3 - dm) < 1e-9 else 'FAIL'}")
RES["K3"] = dict(hand=d3, module=dm, ok=abs(d3 - dm) < 1e-9)

# ---------------------------------------------------------------- symmetry (SPARC G10a galaxies)
def sparc_ref(nm, a0):
    a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
    R, Vo, Vg, Vd, Vb = a[-1, 0], a[-1, 1], a[-1, 3], a[-1, 4], a[-1, 5]
    gb = (Vg * abs(Vg) + 0.5 * Vd * Vd + 0.7 * Vb * Vb) * 1e6 / (R * KPC); go = Vo * Vo * 1e6 / (R * KPC)
    return math.log10(go / (gb * float(nu(gb / a0))))
SYM = {}
for f, a0 in FOOTS.items():
    rows = [physical(OBJ[t], MEAS[t]) for t in sp_t]
    med, lo, hi, d0 = boot(rows, a0, K=Kcen)
    ref = float(np.median([sparc_ref(OBJ[t]["name"], a0) for t in sp_t]))
    unb = abs(med - ref) <= 0.15 and len(sp_t) >= 12
    SYM[f] = dict(S_pipe=med, ci=(lo, hi), S_ref=ref, diff=med - ref, unbiased=bool(unb), n=len(sp_t),
                  per=[(OBJ[t]["name"], float(x), sparc_ref(OBJ[t]["name"], a0)) for t, x in zip(sp_t, d0)])
    P(f"\n[{f}] symmetry: SPARC through our pipeline S_pipe {med:+.3f} [{lo:+.3f}, {hi:+.3f}] vs SPARC's own last point S_ref {ref:+.3f}"
      f" (n {len(sp_t)}): |diff| {abs(med-ref):.3f} -> {'UNBIASED' if unb else 'PIPELINE-BIASED'}")
RES["symmetry"] = SYM

# ---------------------------------------------------------------- HUD real read, per footing
allok = k0ok and k1ok and k2ok and RES["K3"]["ok"]
TAB = {}
for f, a0 in FOOTS.items():
    rows = [physical(OBJ[t], MEAS[t]) for t in hud_t]
    med, lo, hi, d0 = boot(rows, a0, K=Kcen)
    TAB[f] = d0
    sw = {}
    for lab, kw, rk in [("q0 0.20", dict(q0=0.20), {}), ("q0 0.40", dict(q0=0.40), {}), ("q0 0.50", dict(q0=0.50), {}),
                        ("H0 67", {}, dict(H0=67.0)), ("H0 74", {}, dict(H0=74.0)), ("M/L x0.5", {}, dict(ml=0.5)),
                        ("M/L x2", {}, dict(ml=2.0)), ("K x0.95", dict(K=0.95 * Kcen), {}), ("K x1.10", dict(K=1.10 * Kcen), {})]:
        rr = [physical(OBJ[t], MEAS[t], **rk) for t in hud_t] if rk else rows
        kw2 = dict(K=Kcen); kw2.update(kw)
        sw[lab] = boot(rr, a0, ndraw=2000, **kw2)[:3]
    any_reach = any(v[2] >= -0.10 for v in sw.values())
    if len(hud_t) < 80 or not allok: w = "NOT EVALUABLE"
    elif hi >= -0.10: w = "REACHES THE LINE" if SYM[f]["unbiased"] else "NOT EVALUABLE (rescue under a biased pipeline)"
    else: w = "STANDS AT CENTRAL" if any_reach else "STANDS"
    nl = boot(rows, a0, K=Kcen, law=False)[:3]
    RES.setdefault("hud", {})[f] = dict(n=len(hud_t), median=med, ci=(lo, hi), sweeps=sw, word=w, newton=nl,
                                        differential=med - SYM[f]["S_pipe"], sym_unbiased=SYM[f]["unbiased"])
    P(f"\n[{f}] HUD (n {len(hud_t)}) central: median {med:+.3f} [{lo:+.3f}, {hi:+.3f}]; line -0.10")
    for k, v in sw.items(): P(f"    {k:9s} {v[0]:+.3f} [{v[1]:+.3f}, {v[2]:+.3f}]")
    P(f"    information: Newton (nu = 1) {nl[0]:+.3f} [{nl[1]:+.3f}, {nl[2]:+.3f}]; differential HUD - SPARC(pipe) {med - SYM[f]['S_pipe']:+.3f}")
    P(f"[{f}] HUD WORD: {w}")

# raw vs catalogue (information): our W50, flux, q, a_h, r mag vs Leisman / Durbala
cmp = dict(W50=[], S=[], rh=[], ba60=[])
for t in hud_t:
    L = LEIS[t]; m = MEAS[t]; ph = physical(OBJ[t], m)
    cmp["W50"].append(m["spec"]["W50"] / float(L["W50"])); cmp["S"].append(m["spec"]["S"] / float(L["SdV"]))
    cmp["rh"].append(ph["R"] / 3 / float(L["rh"]))
P("\nOurs / Leisman (HUD medians): W50 %.3f, flux %.3f, a_h(semi-major, our D) / r_h %.3f; our q median %.3f, fraction q > 0.7 %.3f"
  % (np.median(cmp["W50"]), np.median(cmp["S"]), np.median(cmp["rh"]), np.median([MEAS[t]["img"]["q"] for t in hud_t]),
     np.mean([MEAS[t]["img"]["q"] > 0.7 for t in hud_t])))
RES["ours_over_leisman"] = {k: float(np.median(v)) for k, v in cmp.items() if v}

# ---------------------------------------------------------------- AGC 114905, optical axis ratio
t = "AGC_114905"; m = MEAS.get(t)
if m and m["img"].get("ok"):
    q, sq = m["img"]["q"], m["img"]["sq"]
    def outer_delta(a0, i):
        s = math.sin(math.radians(31.0)) / math.sin(math.radians(i)); R = 9.9 * KPC
        go = (26.9e3 * s) ** 2 / R; gN = 21.4e3 ** 2 / R
        return math.log10(go / (gN * (0.5 + math.sqrt(0.25 + a0 / gN))))
    ag = {}
    for f, a0 in FOOTS.items():
        rowq = {}
        for q0 in (0.2, 0.3, 0.4, 0.5):
            ii = [float(incl(x, q0)) for x in (min(q + sq, 1), q, max(q - sq, 0.05))]
            rowq[q0] = dict(i=ii, delta=[outer_delta(a0, x) for x in ii])
        best = max(rowq[0.3]["delta"])
        w = "REACHES THE LINE" if best >= -0.10 else "STANDS"
        ag[f] = dict(q=q, sq=sq, by_q0=rowq, word=w)
        P(f"\n[{f}] AGC 114905 optical q = {q:.3f} +- {sq:.3f}; i_opt (q0 0.2 / 0.3 / 0.4 / 0.5) = " +
          " / ".join(f"{rowq[k]['i'][1]:.1f}" for k in (0.2, 0.3, 0.4, 0.5)) + " deg (HI morphology 31 +- 2)")
        P(f"[{f}] outer-ring Delta at i_opt(q0 0.3) [-1, 0, +1 sigma_q]: " + ", ".join(f"{x:+.3f}" for x in rowq[0.3]["delta"]) + f" -> {w}")
    if m["spec"].get("ok"): P(f"AGC 114905 our W50 {m['spec']['W50']:.1f} km/s vs Leisman {LEIS[t]['W50']}; flux {m['spec']['S']:.3f} vs {LEIS[t]['SdV']}")
    RES["agc114905"] = ag
else:
    P("\nAGC 114905: image measurement not usable: " + str(m and m["img"]))

RES["controls_all_pass"] = bool(allok)
with open(os.path.join(HERE, "raw10_table.csv"), "w") as fh:
    wr = csv.writer(fh); wr.writerow(["name", "kind", "W50", "S", "q", "sq", "a_h_arcsec", "D", "Mb", "R_kpc", "Delta_can", "Delta_alt"])
    for kind, ts in (("hud", hud_t), ("sparc", sp_t)):
        for t in ts:
            m = MEAS[t]; ph = physical(OBJ[t], m)
            wr.writerow([OBJ[t]["name"], kind, f"{ph['W50']:.1f}", f"{m['spec']['S']:.3f}", f"{ph['q']:.3f}", f"{ph['sq']:.3f}",
                         f"{m['img']['ah_px']*m['img']['pix']:.2f}", f"{ph['D']:.1f}", f"{ph['Mb']:.3e}", f"{ph['R']:.2f}"] +
                        [f"{float(delta(ph['W50'], ph['q'], ph['Mb'], ph['R'], a0, K=Kcen)):+.4f}" for a0 in FOOTS.values()])
json.dump(RES, open(os.path.join(HERE, "raw10.json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x))
open(os.path.join(HERE, "raw10.out"), "w").write("\n".join(OUT) + "\n")
P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.")
