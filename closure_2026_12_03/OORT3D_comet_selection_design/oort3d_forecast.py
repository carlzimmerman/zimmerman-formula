#!/usr/bin/env python3
"""OORT3D forecast (FROZEN_CRITERIA.md sections 3-8): transfer, calibration of (a)_ref, power and false alarms of every
handle at the real counts, null variants, checks C1-C4, information cells, lane word per footing.

Mocks only: orientations from the OORT1 templates (sha256 checked); the real files give only slots (q, T, first-observation
date, class, era) and counts. No V and no handle statistic is computed on any real comet. Information only.

Usage: caffeinate -i nice -n 17 python3 -I -B oort3d_forecast.py [SCALE] > oort3d_forecast.out
SCALE (default 1.0) multiplies every mock count (a quick test uses 0.05).
"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import oort3d_lib as L

SCALE = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
NM = lambda n: max(20, int(round(n * SCALE)))
TARGET = 0.0615
PGRID = np.round(np.arange(0, 1.0001, 0.05), 2)
NCAL = NM(60)
HANDLES = ("H1", "H2", "H2m", "H3d", "H3a", "H4a", "H4b")
FOOT = ("canonical", "alt")
t_start = time.time()

# ---------------------------------------------------------------- C4 + slots
TPL = {k: L.QTemplate(f) for k, f in (("newton", "tpl_newton.npz"), ("U_can", "tpl_unscreened_canonical.npz"),
                                       ("U_alt", "tpl_unscreened_alt.npz"))}
rows, nraw, bad = L.read_code_structure()          # sha256-checked
SL = L.slots_from_rows(rows)
jo, _ = L.jpl_old_slots(rows)                      # sha256-checked
C4 = dict(templates_match_manifest=True, code_export_sha256_match=True, jpl_table_sha256_match=True)
print("C4: templates (newton, unscreened canonical, unscreened alt) match OORT1 runs/MANIFEST.txt; CODE export and JPL "
      "table sha256 match OORT1 FETCH_LOG.md: PASS")
print(f"slots: CODE {SL['n']} (N {np.sum(SL['cls'] == 'N')}, O {np.sum(SL['cls'] == 'O')}, X {np.sum(SL['cls'] == 'X')}); "
      f"union control {np.sum(SL['cls'] == 'O') + len(jo)} (CODE O + JPL {len(jo)})")

# union-control slots (H4): CODE class O + JPL old; JPL first-observation offsets drawn per mock from the CODE offsets
mO = SL["cls"] == "O"
oinva = np.array([r["inva"] for r in rows])[mO]
QC = np.concatenate([SL["q"][mO], [r["q"] for r in jo]])
TC = np.concatenate([SL["T"][mO], [r["T"] for r in jo]])
YC = np.concatenate([SL["year"][mO], [r["year"] for r in jo]])
IC = np.concatenate([oinva, [r["inva"] for r in jo]])
NCO = int(mO.sum())
QB_CODE = L.qbin(SL["q"])


def ctrl_slots(rng):
    tau = np.empty(len(QC))
    tau[:NCO] = SL["tau0"][mO]
    qb = L.qbin(QC[NCO:])
    for k in range(4):
        m = qb == k
        tau[NCO:][m] = rng.choice(SL["tau0"][QB_CODE == k], size=m.sum())
    return dict(q=QC, T=TC, tau0=tau, year=YC, era=(YC >= 1998).astype(int), cls=np.array(["O"] * len(QC)),
                inva=IC, n=len(QC))


# ---------------------------------------------------------------- one catalogue -> every handle
def one(tr, rng, stats=True):
    aph, p, t, tau = L.mock(SL, tr, TPL, rng)
    out = L.aph_stats(SL, aph)
    if not stats:
        return out
    out.update(L.disc_stats(SL, p, t, tau, rng))
    slc = ctrl_slots(rng)
    a2, _, _, _ = L.mock(slc, tr, TPL, rng)
    out.update(L.ctrl_stats(slc, a2))
    return out


def run(tr, n, seed, stats=True):
    rng = np.random.default_rng(seed)
    res = [one(tr, rng, stats) for _ in range(n)]
    keys = [k for k in res[0] if not k.endswith("_n")]
    return {k: np.array([r[k] for r in res], float) for k in keys}


# ---------------------------------------------------------------- A. transfer and calibration
def cal_curve(base, seed):
    """Mean V of class N (and of class O) over NCAL mocks at each grid p."""
    vN, vO = [], []
    for j, pp in enumerate(PGRID):
        tr = dict(base, p=float(pp))
        r = run(tr, NCAL, seed + j, stats=False)
        vN.append(float(np.nanmean(r["V_N"][:, 0]))); vO.append(float(np.nanmean(r["V_O"][:, 0])))
    return np.array(vN), np.array(vO)


def p_ref_of(vN):
    ok = np.nonzero(vN >= TARGET)[0]
    return (float(PGRID[ok[0]]), True) if len(ok) else (1.0, False)


print(f"\nA. Transfer: mean V of class N (erased truth) and class O (isotropic) over {NCAL} mocks per grid p, selection at the")
print("   discovery position (FROZEN_CRITERIA section 3). Calibration target for (a): class N mean V reaches +0.0615.")
OUT = dict(transfer={}, calibration={}, cells={}, headline={})
seed = 20261300
cells_def = {}
for fo in FOOT:
    for w in (10, 15, 20, 30):
        for mech in ("M1", "M2", "M1-pre"):
            base = L.truth("a", fo, w=float(w), r_ac=0.5, mech=mech)
            vN, vO = cal_curve(base, seed); seed += 100
            OUT["transfer"][f"{fo} w{w} {mech} r_ac0.5"] = dict(V_N=vN.round(4).tolist(), V_O=vO.round(4).tolist())
            pr, ok = p_ref_of(vN)
            print(f"  {fo:9s} w={w:2d} {mech:6s} r_ac 0.5: V_N(p=0,0.5,1) {vN[0]:+.4f} {vN[10]:+.4f} {vN[20]:+.4f}  "
                  f"V_O {vO[0]:+.4f} {vO[10]:+.4f} {vO[20]:+.4f}  p_ref {pr:.2f}{'' if ok else ' (NOT reached; p = 1)'}")
            OUT["calibration"][f"{fo} w{w} {mech} r_ac0.5"] = dict(p_ref=pr, reached=ok)
    for lab, kw in (("r_ac1", dict(r_ac=1.0)), ("era E1 only", dict(era_p=(1.0, 0.0))), ("era E2 only", dict(era_p=(0.0, 1.0)))):
        for w in (15, 20, 30):
            base = L.truth("a", fo, w=float(w), **dict(dict(r_ac=0.5), **kw))
            vN, vO = cal_curve(base, seed); seed += 100
            pr, ok = p_ref_of(vN)
            OUT["transfer"][f"{fo} w{w} M1 {lab}"] = dict(V_N=vN.round(4).tolist(), V_O=vO.round(4).tolist())
            OUT["calibration"][f"{fo} w{w} M1 {lab}"] = dict(p_ref=pr, reached=ok)
            print(f"  {fo:9s} w={w:2d} M1     {lab:11s}: V_N(p=0,0.5,1) {vN[0]:+.4f} {vN[10]:+.4f} {vN[20]:+.4f}  "
                  f"V_O {vO[0]:+.4f} {vO[10]:+.4f} {vO[20]:+.4f}  p_ref {pr:.2f}{'' if ok else ' (NOT reached; p = 1)'}")
print("  OORT1 A2 worst case for comparison (selection on the perihelion direction itself, |b| < 15 deg): unscreened V")
print("  +0.006 -> +0.039 (30 % lost) / +0.078 (60 % lost) (A2 section 3: shifts +0.033 / +0.072).")


def ref_cell(fo, lab, mech="M1", extra=None):
    """Narrowest w in 15, 20, 30 that reaches the target, p_ref there; else w 30, p 1."""
    for w in (15, 20, 30):
        c = OUT["calibration"][f"{fo} w{w} {mech} {lab}"]
        if c["reached"]:
            return w, c["p_ref"], True
    return 30, 1.0, False


# ---------------------------------------------------------------- B. headline truths, nulls
def rates(T, E_a, E_b):
    s = np.sign(E_a - E_b) if E_a != E_b else 1.0
    v, sg = T[:, 0], T[:, 1]
    ok = np.isfinite(v) & np.isfinite(sg) & (sg > 0)
    A = ok & (s * (v - E_b) >= 3 * sg)
    B = ok & (s * (E_a - v) >= 3 * sg)
    return float(A.mean()), float(B.mean())


NH = NM(1000); NN0 = NM(500); NI = NM(400)
print(f"\nB. Headline truths ({NH} mocks each) and null variants ({NN0} each).")
rb = run(L.truth("b"), NH, 20261213)
EB = {h: float(np.nanmean(rb[h][:, 0])) for h in HANDLES}
nulls = {"N1 (b)_ref + Galactic-blind hazards k=1": run(L.truth("b", blind_k=1.0), NN0, 20261215),
         "N2 (b)_ref + Galactic-blind hazards k=2": run(L.truth("b", blind_k=2.0), NN0, 20261216)}
HEAD = {}
for fi, fo in enumerate(FOOT):
    w, pr, ok = ref_cell(fo, "r_ac0.5")
    tra = L.truth("a", fo, w=float(w), p=pr, r_ac=0.5, mech="M1")
    ra = run(tra, NH, 20261211 + fi)
    n0e = run(L.truth("e0", fo, c=0.0, fmem=0.0), NN0, 20261217 + fi)
    EA = {h: float(np.nanmean(ra[h][:, 0])) for h in HANDLES}
    tab = {}
    for h in HANDLES:
        Aa, Ba = rates(ra[h], EA[h], EB[h])
        Ab, Bb = rates(rb[h], EA[h], EB[h])
        Ae, _ = rates(n0e[h], EA[h], EB[h])
        An = {k: rates(v[h], EA[h], EB[h])[0] for k, v in nulls.items()}
        sig = float(np.nanmedian(np.concatenate([ra[h][:, 1], rb[h][:, 1]])))
        tab[h] = dict(E_a=EA[h], E_b=EB[h], sigma_median=sig, sep_sigma=abs(EA[h] - EB[h]) / sig,
                      P_A_given_a=Aa, P_B_given_b=Bb, power=min(Aa, Bb),
                      P_A_given_b_N0=Ab, P_B_given_a=Ba, P_A_given_N0e=Ae, P_A_given_N1=An[list(nulls)[0]],
                      P_A_given_N2=An[list(nulls)[1]],
                      median_T_a=float(np.nanmedian(ra[h][:, 0])), median_T_b=float(np.nanmedian(rb[h][:, 0])))
        tab[h]["false_alarm"] = max(Ab, Ba, Ae, An[list(nulls)[0]], An[list(nulls)[1]])
        tab[h]["counts"] = tab[h]["false_alarm"] <= 0.05
        tab[h]["C1_pass"] = (Ab <= 0.05) and (Ae <= 0.05)
        mid = 0.5 * (EA[h] + EB[h]); s = np.sign(EA[h] - EB[h])
        tab[h]["C2_pass"] = bool(s * (tab[h]["median_T_a"] - mid) > 0 and Aa >= Ab)
        tab[h]["C3_pass"] = bool(s * (mid - tab[h]["median_T_b"]) > 0 and Bb >= Ba)
    HEAD[fo] = dict(a_ref=dict(w=w, p=pr, reached=ok, r_ac=0.5, mech="M1"), handles=tab,
                    mean_V_N_a=float(np.nanmean(ra["V_N"][:, 0])), mean_V_O_a=float(np.nanmean(ra["V_O"][:, 0])),
                    mean_V_N_b=float(np.nanmean(rb["V_N"][:, 0])), mean_V_O_b=float(np.nanmean(rb["V_O"][:, 0])))
    print(f"\n  footing {fo}: (a)_ref w = {w} deg, p_ref = {pr:.2f} ({'reached' if ok else 'NOT reached'}), r_ac 0.5, M1; "
          f"mean V class N / O: (a) {HEAD[fo]['mean_V_N_a']:+.4f} / {HEAD[fo]['mean_V_O_a']:+.4f}, "
          f"(b) {HEAD[fo]['mean_V_N_b']:+.4f} / {HEAD[fo]['mean_V_O_b']:+.4f}")
    print(f"  {'handle':6s} {'E_a':>8s} {'E_b':>8s} {'sigma':>7s} {'sep':>5s} {'P(A|a)':>7s} {'P(B|b)':>7s} {'power':>6s} "
          f"{'P(A|b)':>7s} {'P(B|a)':>7s} {'A|N0e':>6s} {'A|N1':>6s} {'A|N2':>6s} {'FA':>6s} counts C1 C2 C3")
    for h in HANDLES:
        d = tab[h]
        print(f"  {h:6s} {d['E_a']:+8.4f} {d['E_b']:+8.4f} {d['sigma_median']:7.4f} {d['sep_sigma']:5.2f} "
              f"{d['P_A_given_a']:7.3f} {d['P_B_given_b']:7.3f} {d['power']:6.3f} {d['P_A_given_b_N0']:7.3f} "
              f"{d['P_B_given_a']:7.3f} {d['P_A_given_N0e']:6.3f} {d['P_A_given_N1']:6.3f} {d['P_A_given_N2']:6.3f} "
              f"{d['false_alarm']:6.3f} {'yes' if d['counts'] else 'no ':3s}    {'P' if d['C1_pass'] else 'F'}  "
              f"{'P' if d['C2_pass'] else 'F'}  {'P' if d['C3_pass'] else 'F'}")
OUT["headline"] = HEAD

# ---------------------------------------------------------------- C. information cells (one factor at a time)
print(f"\nC. Information cells ({NI} mocks per cell and footing): each (a) variation with its own calibrated p (or p = 1),")
print("   powers against the headline (b)_ref with the cell's own E_a. No word.")
cells = [("w10 M1 r_ac0.5", dict(w=10.0, mech="M1", r_ac=0.5), "w10 M1 r_ac0.5"),
         ("w20 M1 r_ac0.5", dict(w=20.0, mech="M1", r_ac=0.5), "w20 M1 r_ac0.5"),
         ("w30 M1 r_ac0.5", dict(w=30.0, mech="M1", r_ac=0.5), "w30 M1 r_ac0.5"),
         ("w15 M2 r_ac0.5", dict(w=15.0, mech="M2", r_ac=0.5), "w15 M2 r_ac0.5"),
         ("w15 M1-pre r_ac0.5", dict(w=15.0, mech="M1-pre", r_ac=0.5), "w15 M1-pre r_ac0.5"),
         ("w15 M1 r_ac1 (no longitude dependence)", dict(w=15.0, mech="M1", r_ac=1.0), "w15 M1 r_ac1"),
         ("w15 M1 era E1 only", dict(w=15.0, mech="M1", r_ac=0.5, era_p=(1.0, 0.0)), "w15 M1 era E1 only"),
         ("w15 M1 era E2 only", dict(w=15.0, mech="M1", r_ac=0.5, era_p=(0.0, 1.0)), "w15 M1 era E2 only")]
ci = 0
for lab, kw, ck in cells:
    OUT["cells"][lab] = {}
    for fi, fo in enumerate(FOOT):
        c = OUT["calibration"][f"{fo} {ck}"]
        tra = L.truth("a", fo, p=c["p_ref"], **kw)
        ra = run(tra, NI, 20261400 + ci); ci += 1
        row = {}
        for h in HANDLES:
            EA = float(np.nanmean(ra[h][:, 0]))
            Aa, _ = rates(ra[h], EA, EB[h]); _, Bb = rates(rb[h], EA, EB[h])
            row[h] = dict(E_a=EA, P_A_given_a=Aa, P_B_given_b=Bb, power=min(Aa, Bb))
        OUT["cells"][lab][fo] = dict(p=c["p_ref"], reached=c["reached"], mean_V_N=float(np.nanmean(ra["V_N"][:, 0])),
                                     mean_V_O=float(np.nanmean(ra["V_O"][:, 0])), handles=row)
        print(f"  {lab:40s} {fo:9s} p {c['p_ref']:.2f}{'' if c['reached'] else '*'} V_N {OUT['cells'][lab][fo]['mean_V_N']:+.4f}  "
              + "  ".join(f"{h} {row[h]['power']:.2f}" for h in HANDLES))
print("  (* = target not reached; p = 1)")

# (b) variant: old comets keep the pattern only at large a (H4b's own case)
med = float(np.median(IC))
rbs = run(L.truth("b", fmem_split=(med, 1.0, 0.4)), NI, 20261500)
E_bs = float(np.nanmean(rbs["H4b"][:, 0]))
OUT["cells"]["(b) f_mem 1 above / 0.4 below the median a (H4b)"] = dict(
    E_b=E_bs, E_b_headline=EB["H4b"], sigma_median=float(np.nanmedian(rbs["H4b"][:, 1])),
    P_reads_beyond_3sigma_from_0=float(np.mean(np.abs(rbs["H4b"][:, 0]) >= 3 * rbs["H4b"][:, 1])))
print(f"  (b) with f_mem 1 above / 0.4 below the median a: H4b mean {E_bs:+.4f} (headline (b) {EB['H4b']:+.4f}); "
      f"sigma {OUT['cells']['(b) f_mem 1 above / 0.4 below the median a (H4b)']['sigma_median']:.4f}; "
      f"|T| >= 3 sigma in {OUT['cells']['(b) f_mem 1 above / 0.4 below the median a (H4b)']['P_reads_beyond_3sigma_from_0']:.3f}")

# information rows added after the freeze (departure D-OORT3D-03; no word): the smallest deficits H2 sees, beside the
# selection bias of V they cause (w 15 deg, M1, r_ac 0.5)
print(f"\nC2. H2 against small deficits (information, D-OORT3D-03; {NI} mocks per row): P(H2 reads 3 sigma below E_b) and")
print("    the mean V of class N (erased) and class O (isotropic) at that deficit.")
OUT["h2_small_deficits"] = {}
for fi, fo in enumerate(FOOT):
    for j, pp in enumerate((0.1, 0.2, 0.3, 0.4, 0.5)):
        r = run(L.truth("a", fo, w=15.0, p=pp, r_ac=0.5, mech="M1"), NI, 20261600 + 10 * fi + j)
        v, sg = r["H2"][:, 0], r["H2"][:, 1]
        pa = float(np.mean(v - EB["H2"] <= -3 * sg))
        OUT["h2_small_deficits"][f"{fo} p{pp}"] = dict(P_A=pa, mean_T=float(np.nanmean(v)),
                                                      V_N=float(np.nanmean(r["V_N"][:, 0])), V_O=float(np.nanmean(r["V_O"][:, 0])))
        print(f"  {fo:9s} p {pp:.1f}: H2 mean {np.nanmean(v):+.3f}, P(A) {pa:.3f}; mean V class N {np.nanmean(r['V_N'][:, 0]):+.4f}, "
              f"class O {np.nanmean(r['V_O'][:, 0]):+.4f}")

# ---------------------------------------------------------------- D. checks and word
print("\nD. Checks and word, per footing (FROZEN_CRITERIA sections 6-7).")
WORD = {}
for fo in FOOT:
    tab = HEAD[fo]["handles"]
    c1 = all(tab[h]["C1_pass"] for h in HANDLES)
    cnt = [h for h in HANDLES if tab[h]["counts"]]
    best = max(cnt, key=lambda h: tab[h]["power"]) if cnt else max(HANDLES, key=lambda h: tab[h]["power"])
    c2, c3 = tab[best]["C2_pass"], tab[best]["C3_pass"]
    bp = tab[best]["power"] if cnt else 0.0
    if not (c1 and c2 and c3):
        w = "NO WORD"
    elif cnt and bp >= 0.5:
        w = f"A HANDLE HAS POWER ({best})"
    elif cnt and bp >= 0.25:
        w = "MARGINAL"
    else:
        w = "NO HANDLE ON DISK"
    WORD[fo] = dict(word=w, best=best, best_power=bp, counting=cnt, C1=c1, C2=c2, C3=c3, C4=True)
    print(f"  {fo}: C1 {'PASS' if c1 else 'FAIL'}, C2 {'PASS' if c2 else 'FAIL'} ({best}), C3 {'PASS' if c3 else 'FAIL'} "
          f"({best}), C4 PASS; counting handles {cnt}; best {best} power {bp:.3f} -> {w}")
OUT["word"] = WORD
OUT["C4"] = C4
OUT["mocks"] = dict(headline=NH, nulls=NN0, cells=NI, calibration_per_p=NCAL, scale=SCALE)
OUT["forced_slots"] = dict(forced=L.FORCED[0], of_slots=L.FORCED[1])
print(f"forced slots (D-OORT3D-02): {L.FORCED[0]} of {L.FORCED[1]} mock slots")
OUT["runtime_s"] = round(time.time() - t_start, 1)
json.dump(OUT, open(os.path.join(HERE, "oort3d_forecast.json" if SCALE == 1.0 else "oort3d_forecast_test.json"), "w"), indent=1)
print(f"\nruntime {OUT['runtime_s']} s. Mocks only; no V and no handle statistic computed on any real comet. Adopts nothing.")
