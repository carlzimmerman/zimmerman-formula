#!/usr/bin/env python3
"""OORT1 Amendment A2 DRAFT (CODE catalogue): power forecast and the discovery-sky selection twin T5.

DRAFT, information only. Reads no catalogue and fetches nothing: mocks are drawn from the lane's committed templates
(runs/tpl_*.npz, sha256 checked against runs/MANIFEST.txt). Adopts nothing; changes no registered label.

Machinery imported unchanged from the lane: oort1_stats (load_template, mock, V_stat, V_pred, word, select's frozen shape,
C_MAX) and oort1_common (frames, random_unit). oort1_forecast.py itself cannot be imported: its module body runs the full
forecast at import time and rewrites oort1_forecast.json, so the frozen power gate is reproduced here exactly as
oort1_data_orig.py applies it (1,000 unscreened mocks per footing, seed 20261204, seen = V at least 3 sigma below
(1 - C_MAX) V_N with the mock's own V_N and its empirical sigma). The discovery-sky selection of twin T5 is new in A2 and
is written here as a separate function; the frozen selection oort1_stats.select is not altered.

Usage: caffeinate -i nice -n 17 python3 -I -B oort1_a2_forecast.py [NMOCK] > oort1_a2_forecast.out
"""
import os, sys, hashlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort1_common as C
import oort1_stats as S

NMOCK = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
N_LIST = (140, 160, 200, 230, 250, 290)
N_EARLIER = 87                      # comets of the A1 look (J/MNRAS/472/4634 primary cut)
GATE = 0.5                          # frozen power gate
FLOOR = 1.0 - S.C_MAX               # Newton band floor factor (0.6)
AP, NN = "ANISOTROPY AS PREDICTED BY THE UNSCREENED LAW", "NO ANISOTROPY BEYOND THE NEWTONIAN TIDE"


def manifest_ok(fn):
    want = None
    for line in open(os.path.join(HERE, "runs", "MANIFEST.txt")):
        p = line.split()
        if len(p) >= 2 and p[1] == fn:
            want = p[0]
    d = np.load(os.path.join(HERE, "runs", fn))
    h = hashlib.sha256()
    for k in sorted(d.files):
        h.update(k.encode()); h.update(d[k].tobytes())
    return want is not None and h.hexdigest() == want


TPL = {}
for k, fn in (("newton", "tpl_newton.npz"), ("U_can", "tpl_unscreened_canonical.npz"),
              ("U_alt", "tpl_unscreened_alt.npz")):
    if not manifest_ok(fn):
        sys.exit(f"REFUSED: runs/{fn} does not match runs/MANIFEST.txt")
    TPL[k] = S.load_template(os.path.join(HERE, "runs", fn), k)
print("templates newton, unscreened canonical, unscreened alt: sha256 match runs/MANIFEST.txt")


def power(N, U, rng, nm):
    """Frozen power gate at N (as oort1_data_orig.py): fraction of unscreened mocks seen at 3 sigma."""
    s3 = []
    for _ in range(nm):
        a = S.mock(TPL[U], N, rng)
        Vm, _, se = S.V_stat(a)
        s3.append((Vm - FLOOR * S.V_pred(TPL["newton"], a)) / se <= -3)
    return float(np.mean(s3))


# ---------------------------------------------------------------- A. power table (frozen gate, frozen selection)
print(f"\nA. Power = fraction of {NMOCK} unscreened-template mocks with V at least 3 sigma below the Newton band floor")
print("   (frozen gate: the word is NO POWER below 0.5). Frozen mock selection (oort1_stats.select, nominal shape).")
print("   Seed 20261204 (the frozen gate seed), one generator run through the table in the order printed.")
rng = np.random.default_rng(20261204)
rows = []
for label, Ns in (("all kept comets", N_LIST), ("not in the 87 of the A1 look (N - 87)", tuple(n - N_EARLIER for n in N_LIST))):
    print(f"\n  reading: {label}")
    print(f"  {'N':>5s} {'canonical':>10s} {'alt':>10s}  gate")
    for N in Ns:
        pc, pa = power(N, "U_can", rng, NMOCK), power(N, "U_alt", rng, NMOCK)
        g = "passes both" if min(pc, pa) >= GATE else ("passes one" if max(pc, pa) >= GATE else "NO POWER both")
        rows.append((label, N, pc, pa))
        print(f"  {N:5d} {pc:10.3f} {pa:10.3f}  {g}")




# ---------------------------------------------------------------- B/C. discovery-sky selection twin T5
def select_ds(aph, rng, k=1.0, plane=0.0):
    """Discovery-sky selection (A2 twin T5, PROVISIONAL shape) on the perihelion direction, two discovery eras.
    Era 1 (half the comets, before the large surveys): favours the north and low ecliptic latitude; south of
    dec -40 deg suppressed. Era 2 (half, survey era): weaker north bias. k scales these amplitudes (1 nominal,
    2 strong). plane: fraction of comets lost when the perihelion direction lies at |b| < 15 deg (Galactic-plane
    discovery deficit, both eras; applied to the perihelion direction itself, the worst case)."""
    per = -aph
    beta = np.arcsin(np.clip(S.gal_to_ecl(per)[:, 2], -1, 1))
    sdec = np.einsum("ij,jk->ik", per, C.R_EQ2GAL)[:, 2]
    era1 = rng.uniform(size=len(per)) < 0.5
    a_dec = np.where(era1, min(0.6 * k, 0.95), min(0.25 * k, 0.95))
    a_ecl = np.where(era1, 0.6 * k, 0.3 * k)
    s = (1 + a_ecl * np.cos(beta) ** 2) * (1 + a_dec * sdec)
    s = s * np.where(era1 & (sdec < np.sin(np.radians(-40))), max(1 - 0.45 * k, 0.05), 1.0)
    if plane > 0:
        s = s * np.where(np.abs(per[:, 2]) < np.sin(np.radians(15)), 1 - plane, 1.0)
    return rng.uniform(size=len(s)) < s / s.max()


def mock_ds(tpl, n, rng, k=1.0, plane=0.0, c=0.0):
    """As oort1_stats.mock, with select_ds in place of the frozen select; tpl None = isotropic sky."""
    out, need = [], n
    while need > 0:
        m = 6 * need + 50
        nc = m if tpl is None else rng.binomial(m, c)
        parts = [C.random_unit(nc, rng)] + ([] if tpl is None else [tpl.draw(m - nc, rng)])
        a = np.concatenate(parts)
        rng.shuffle(a)
        a = a[select_ds(a, rng, k, plane)]
        out.append(a[:need]); need -= len(a[:need])
    return np.concatenate(out)


def bound_B(rng, k, plane, n_ctrl):
    """A2 control: dynamically old comets of the same export (isotropic sky here) through the same selection.
    B = max(0, V_ctrl + 2 sigma_ctrl): one-sided bound on the Galactic-latitude selection bias of V."""
    a = mock_ds(None, n_ctrl, rng, k, plane)
    V, _, se = S.V_stat(a)
    return max(0.0, V + 2 * se)


def word_a2(V, s, VN, VU, B):
    """A2 reading, frozen words and thresholds. A Galactic-plane discovery deficit can only RAISE V, so the
    selection-free value lies in [V - B, V]. AP: from V as measured (frozen rule). NN / SD: only if the frozen
    condition holds over the whole interval: NN if dU(V - B) >= 3, dNlo(V - B) >= -2 and dNhi(V) <= 2; SD if
    dU(V - B) >= 3 (not NN), or dU(V) <= -3. Otherwise UNDECIDED. B = None (control too small): NN / SD not
    available."""
    wv = S.word(V, s, VN, VU)
    if wv[0] == AP:
        return AP, wv
    if B is None:
        return "UNDECIDED", wv
    dU_lo, dU_hi = (V - B - VU) / s, (V - VU) / s
    dNlo_lo, dNhi_hi = (V - B - (1 - S.C_MAX) * VN) / s, (V - VN) / s
    if dU_lo >= 3:
        return (NN if (dNlo_lo >= -2 and dNhi_hi <= 2) else SD), wv
    if dU_hi <= -3:
        return SD, wv
    return "UNDECIDED", wv


SD = "UNSCREENED-LAW SIZE DISFAVOURED"


def t5(src, ref, N, k, plane, c, rng, nm, n_ctrl=None):
    raw, a2 = [], []
    for _ in range(nm):
        a = mock_ds(TPL[src], N, rng, k, plane, c)
        V, _, se = S.V_stat(a)
        VN, VU = S.V_pred(TPL["newton"], a), S.V_pred(TPL[ref], a)
        raw.append(S.word(V, se, VN, VU))
        if n_ctrl is not None:
            B = bound_B(rng, k, plane, n_ctrl) if n_ctrl >= 30 else None
            a2.append(word_a2(V, se, VN, VU, B)[0])
    wd = np.array([x[0] for x in raw]); dU = np.array([x[1] for x in raw]); dNhi = np.array([x[3] for x in raw])
    r = dict(AP=float(np.mean(wd == AP)), NN=float(np.mean(wd == NN)), SD=float(np.mean(wd == SD)),
             within2_VN=float(np.mean(np.abs(dNhi) <= 2)), absdU_le2=float(np.mean(np.abs(dU) <= 2)))
    if a2:
        a2 = np.array(a2)
        r.update(A2_AP=float(np.mean(a2 == AP)), A2_NN=float(np.mean(a2 == NN)), A2_SD=float(np.mean(a2 == SD)),
                 A2_UD=float(np.mean(a2 == "UNDECIDED")))
    return r


def verdict(src, c, r, a2=False):
    if src == "newton":
        ok = (r["A2_AP"] if a2 else r["AP"]) <= 0.05 and (a2 or c > 0 or r["within2_VN"] >= 0.90)
    else:
        ok = ((r["A2_NN"] + r["A2_SD"]) <= 0.05) if a2 else (r["NN"] <= 0.05 and r["absdU_le2"] >= 0.90)
    return "PASS" if ok else "FAIL"


NT5 = max(200, NMOCK // 2)
CASES = (("newton", "U_can", 0.0), ("newton", "U_can", 0.2), ("U_can", "U_can", 0.0), ("U_alt", "U_alt", 0.0))
print(f"\nB. Twin T5a: discovery-sky selection with NO Galactic-latitude dependence (two eras, declination, southern")
print(f"   deficit, ecliptic latitude), frozen V and frozen words. {NT5} mocks per cell, seed 20261205. Pass rules:")
print("   Newtonian truth: AP rate <= 0.05 and |V - V_N| <= 2 sigma in >= 0.90 (c = 0; with c = 0.2 the AP rate only).")
print("   Erased (unscreened) truth: NN rate <= 0.05 and |V - V_U| <= 2 sigma in >= 0.90.")
rng = np.random.default_rng(20261205)
for N in (250, 163):
    for k in (1.0, 2.0):
        for src, ref, c in CASES:
            r = t5(src, ref, N, k, 0.0, c, rng, NT5)
            print(f"  N={N:3d} k={k:.0f} truth={src:6s} c={c:.1f}: AP {r['AP']:.3f} NN {r['NN']:.3f} SD {r['SD']:.3f} "
                  f"|dN|<=2 {r['within2_VN']:.3f} |dU|<=2 {r['absdU_le2']:.3f}  {verdict(src, c, r)}")

N_CTRL = 74     # expected control size: 369 comets minus 295 in the Oort spike (scout; anonymous subset UNKNOWN)
print(f"\nC. Twin T5b: the same selection PLUS a Galactic-plane discovery deficit (perihelion |b| < 15 deg loses a")
print(f"   fraction 'plane' of comets). Frozen V is blind to selection in ecliptic latitude, NOT in Galactic latitude.")
print(f"   'raw' = frozen V and frozen words; 'A2' = the A2 two-sided reading with the in-catalogue control of")
print(f"   N_ctrl = {N_CTRL} old comets (B = max(0, V_ctrl + 2 sigma_ctrl)). {NT5} mocks per cell, seed 20261206.")
print("   T5b pass (A2 reading): Newtonian truth AP <= 0.05; erased truth NN + SD <= 0.05.")
rng = np.random.default_rng(20261206)
for N in (250, 163):
    for plane in (0.3, 0.6):
        for src, ref, c in CASES:
            r = t5(src, ref, N, 1.0, plane, c, rng, NT5, n_ctrl=N_CTRL)
            print(f"  N={N:3d} plane={plane:.1f} truth={src:6s} c={c:.1f}: raw AP {r['AP']:.3f} NN {r['NN']:.3f} SD {r['SD']:.3f} "
                  f"[raw twin {verdict(src, c, r)}] | A2 AP {r['A2_AP']:.3f} NN {r['A2_NN']:.3f} SD {r['A2_SD']:.3f} "
                  f"UD {r['A2_UD']:.3f} [A2 twin {verdict(src, c, r, True)}]")
print("\n   Newton-side reach of the A2 reading with NO plane deficit in truth (B still estimated from the control):")
for N in (250, 290, 163):
    for src, ref, c in (("newton", "U_can", 0.0), ("U_can", "U_can", 0.0)):
        r = t5(src, ref, N, 1.0, 0.0, c, rng, NT5, n_ctrl=N_CTRL)
        print(f"  N={N:3d} plane=0.0 truth={src:6s}: A2 AP {r['A2_AP']:.3f} NN {r['A2_NN']:.3f} SD {r['A2_SD']:.3f} "
              f"UD {r['A2_UD']:.3f}")



# ---------------------------------------------------------------- D. which selections V corrects; the Galactic mask
def sel_one(aph, rng, dec=0.0, south=0.0, ecl=0.0, plane=0.0):
    per = -aph
    beta = np.arcsin(np.clip(S.gal_to_ecl(per)[:, 2], -1, 1))
    sdec = np.einsum("ij,jk->ik", per, C.R_EQ2GAL)[:, 2]
    s = (1 + ecl * np.cos(beta) ** 2) * (1 + dec * sdec)
    s = s * np.where(sdec < np.sin(np.radians(-40)), 1 - south, 1.0)
    s = s * np.where(np.abs(per[:, 2]) < np.sin(np.radians(15)), 1 - plane, 1.0)
    return rng.uniform(size=len(s)) < s / s.max()


def eiso_mask(bm):
    sbm, L, E = np.sin(np.radians(bm)), np.linspace(0, 2 * np.pi, 4321)[:-1], []
    for sb in S._SBG:
        cb = np.sqrt(max(0.0, 1 - sb * sb))
        ug = np.einsum("ij,kj->ik", np.stack([cb * np.cos(L), cb * np.sin(L), np.full_like(L, sb)], 1), C.R_ECL2GAL)
        m = np.abs(ug[:, 2]) >= sbm
        E.append(S.fb(ug[m]).mean() if m.any() else np.nan)
    return np.array(E)


def V_mask(aph, bm, E):
    a = aph[np.abs(aph[:, 2]) >= np.sin(np.radians(bm))]
    _, sb = S.ecl_lam_sb(a)
    return float(np.mean(S.fb(a) - np.interp(sb, S._SBG, E)))


print("\nD. One selection at a time (400,000 template draws each, seed 20261207): V of the selected draws.")
print("   V conditions on ecliptic latitude, so only a selection in Galactic latitude should move it.")
rng = np.random.default_rng(20261207)
for lab, kw in (("none", {}), ("declination 0.6", dict(dec=0.6)), ("declination 0.95", dict(dec=0.95)),
                ("south of dec -40 deg, 90 % lost", dict(south=0.9)), ("ecliptic 1.2", dict(ecl=1.2)),
                ("Galactic plane |b|<15, 30 % lost", dict(plane=0.3)), ("Galactic plane |b|<15, 60 % lost", dict(plane=0.6))):
    vals = []
    for k in ("newton", "U_can"):
        a = TPL[k].draw(400000, rng)
        vals.append(S.V_stat(a[sel_one(a, rng, **kw)])[0])
    print(f"  {lab:34s} Newton V {vals[0]:+.4f}   unscreened V {vals[1]:+.4f}")
print("\n   Galactic-latitude mask (drop |b| < bm; isotropic reference conditioned on beta inside the mask), no selection:")
for bm in (15, 20):
    E = eiso_mask(bm)
    v = [V_mask(TPL[k].draw(400000, rng), bm, E) for k in ("newton", "U_can")]
    print(f"  bm = {bm} deg: Newton V_mask {v[0]:+.4f}   unscreened V_mask {v[1]:+.4f}   (unmasked: +0.104 / +0.006)")
print("\nInformation only. No catalogue read, nothing fetched. Adopts nothing; no registered label changes.")
