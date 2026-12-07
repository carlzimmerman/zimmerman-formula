#!/usr/bin/env python3
"""PSR1 grader: evaluability gate and words for pulsar line-of-sight accelerations, law field against predicted halo.

  python3 -I psr1_grade.py <repo root> gate  [--mutate-los]
  python3 -I psr1_grade.py <repo root> grade <measured csv: compilation,name,a_m_s2> <tag> [--mutate-los]

gate : predictions at every pulsar from the committed field tables (psr1_eval), K0 (f) on the tables, and the
       evaluability sum S per compilation, footing, census row and halo mass. Reads no measured value.
grade: chi2 of each model, D = chi2_H - chi2_L, words (primary compilation only), leave-one-out, red-team rows.
--mutate-los reverses the line of sight in every prediction (frozen MUTATE); outputs get _MUTATE in their names.

Frozen rules (PSR1_CRITERIA.md, departures 1 and 2): gate S >= 2 and word |D| >= 4 on every one of the four
halo-free census rows and every one of LFL1's four halo masses, per footing; primary compilation Moran2024.
kappa = 1/2 FITTED. Footings never pooled. A halo is a comparison model only. Adopts nothing.
"""
import csv, json, math, os, sys
import numpy as np

LANE = os.path.join("closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
INFO_ROW = ("McMillan (information)", "mcm")
MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
FOOTINGS = ["canonical", "alt"]
PRIMARY, BESIDE = "Moran2024", "Donlon2024"
S_LINE, D_LINE = 2.0, 4.0
ZSUN_PRIMARY_KPC = 0.0208
G_SI, KPC, MSUN = 6.6743e-11, 3.0856775814913673e19, 1.98847e30


def out_name(base, mutate, ext):
    return base + ("_MUTATE" if mutate else "") + ext


def predictions(root, mutate, zsun):
    sys.path.insert(0, os.path.join(root, LANE))
    import psr1_eval
    FL = psr1_eval.load_fields(root)
    pos = list(csv.DictReader(open(os.path.join(root, LANE, "psr1_positions.csv"))))
    P = {}
    for r in pos:
        for key, F in FL.items():
            res = psr1_eval.delta_a(F, float(r["l_deg"]), float(r["b_deg"]), float(r["d_kpc"]), mutate=mutate, zsun=zsun)
            if not res["covered"]:
                raise SystemExit(f"NOT COVERED: {r['name']} in {key}")
            P[(r["compilation"], r["name"], key)] = (res["dalos"], res["vert"], res["plane"], res["R"], res["z"])
    return pos, P, FL


def key_of(model, footing, census):
    return f"L_{footing}__{census}" if model == "L" else f"{model}__{census}"


def k0f(FL, say):
    """Integrated field equation and zero circulation on the committed tables (departure 2, item 6)."""
    ok = True; worst_flux = worst_circ = 0.0
    boxes = [(7.05, 9.05, 0.3), (7.05, 9.05, 1.0), (6.05, 10.05, 3.0), (4.05, 12.05, 1.0), (0.55, 16.05, 5.0)]
    loops = [(7.05, 9.05, 0.1, 1.0), (5.05, 11.05, 0.3, 3.0), (2.05, 15.05, 0.05, 5.0)]
    for census in [c for _, c in ROWS] + [INFO_ROW[1]]:
        zN = np.load_from = None
        N = FL[f"N__{census}"]
        for foot in FOOTINGS:
            Lf = FL[f"L_{foot}__{census}"]; a0 = Lf["meta"]["a0_SI"]
            R = Lf["iR"].grid[0]; z = Lf["iR"].grid[1]
            gRL, gzL = Lf["iR"].values, Lf["iz"].values
            gRN, gzN = N["iR"].values, N["iz"].values
            mu = np.hypot(gRL, gzL) / a0; mu = mu / (1.0 + mu)
            FRL, FzL = mu * gRL, mu * gzL
            line = []
            for (R1, R2, z1) in boxes:
                i1, i2 = int(np.argmin(abs(R - R1))), int(np.argmin(abs(R - R2)))
                jp = int(np.argmin(abs(z - z1))); jm = int(np.argmin(abs(z + z[jp])))
                def flux(FR, Fz):
                    top = np.trapz(2 * np.pi * R[i1:i2 + 1] * Fz[i1:i2 + 1, jp], R[i1:i2 + 1])
                    bot = -np.trapz(2 * np.pi * R[i1:i2 + 1] * Fz[i1:i2 + 1, jm], R[i1:i2 + 1])
                    so = 2 * np.pi * R[i2] * np.trapz(FR[i2, jm:jp + 1], z[jm:jp + 1])
                    si = -2 * np.pi * R[i1] * np.trapz(FR[i1, jm:jp + 1], z[jm:jp + 1])
                    return top + bot + so + si
                fl, fn = flux(FRL, FzL), flux(gRN, gzN)
                dev = fl / fn - 1.0; worst_flux = max(worst_flux, abs(dev)); line.append(f"{dev * 100:+.3f}%")
                if abs(dev) > 0.01: ok = False
            cl = []
            for (R1, R2, za, zb) in loops:
                i1, i2 = int(np.argmin(abs(R - R1))), int(np.argmin(abs(R - R2)))
                ja, jb = int(np.argmin(abs(z - za))), int(np.argmin(abs(z - zb)))
                s1 = np.trapz(gRL[i1:i2 + 1, ja], R[i1:i2 + 1]); s3 = np.trapz(gRL[i1:i2 + 1, jb], R[i1:i2 + 1])
                s2 = np.trapz(gzL[i2, ja:jb + 1], z[ja:jb + 1]); s4 = np.trapz(gzL[i1, ja:jb + 1], z[ja:jb + 1])
                c = (s1 + s2 - s3 - s4) / (abs(s1) + abs(s2) + abs(s3) + abs(s4))
                worst_circ = max(worst_circ, abs(c)); cl.append(f"{c * 100:+.3f}%")
                if abs(c) > 0.01: ok = False
            say(f"  K0(f) L {foot:9s} {census:13s} flux(mu g_L)/flux(g_N) - 1: {' '.join(line)} | circulation: {' '.join(cl)}")
    say(f"  [{'PASS' if ok else 'FAIL'}] K0(f) integrated field equation within 1 % (worst {worst_flux * 100:.3f}%) and "
        f"circulation under 1 % (worst {worst_circ * 100:.3f}%), 5 boxes and 3 loops, 5 census rows, both footings")
    return ok, worst_flux, worst_circ


def s_table(pos, P, comp, say, J):
    kept = [r for r in pos if r["compilation"] == comp and r["kept"] == "1"]
    res = {}
    for foot in FOOTINGS:
        for label, census in ROWS + [INFO_ROW]:
            for m in MASSES:
                s2 = sv = sp = 0.0; contrib = []
                for r in kept:
                    a = P[(comp, r["name"], key_of("L", foot, census))]; b = P[(comp, r["name"], key_of(m, foot, census))]
                    sg = float(r["sigma_m_s2"])
                    t = ((a[0] - b[0]) / sg) ** 2; s2 += t; contrib.append((t, r["name"]))
                    sv += ((a[1] - b[1]) / sg) ** 2; sp += ((a[2] - b[2]) / sg) ** 2
                contrib.sort(reverse=True)
                res[(foot, census, m)] = dict(S=math.sqrt(s2), S_vert=math.sqrt(sv), S_plane=math.sqrt(sp),
                                              top=[(n, round(t, 3)) for t, n in contrib[:4]], n=len(kept))
    say(f"\n--- evaluability sum S, {comp} ({len(kept)} kept pulsars): rows = census, columns = halo mass "
        f"(S; vertical part alone; in-plane part alone)")
    for foot in FOOTINGS:
        say(f"  footing {foot}")
        for label, census in ROWS + [INFO_ROW]:
            cells = [res[(foot, census, m)] for m in MASSES]
            say(f"    {label:22s} " + "  ".join(f"{c['S']:6.2f} ({c['S_vert']:5.2f}; {c['S_plane']:5.2f})" for c in cells))
        graded = [res[(foot, c, m)]["S"] for _, c in ROWS for m in MASSES]
        smin = min(graded)
        say(f"    smallest S on the four graded rows and four masses: {smin:.3f} -> "
            f"{'EVALUABLE' if smin >= S_LINE else 'NOT EVALUABLE'}"
            + ("" if smin >= S_LINE else f" (errors would have to shrink by x{S_LINE / smin:.2f}; at T^-2.5 that is a "
               f"timing baseline x{(S_LINE / smin) ** 0.4:.2f})"))
        c = res[(foot, ROWS[2][1], "H_M117")]
        say(f"    largest contributions to S^2 (middle upper, M200 1.17e12): " + ", ".join(f"{n} {t:.2f}" for n, t in c["top"]))
        J[f"S_{comp}_{foot}"] = dict(min_graded=smin, evaluable=bool(smin >= S_LINE),
                                     table={f"{c_}|{m}": res[(foot, c_, m)] for _, c_ in ROWS + [INFO_ROW] for m in MASSES})
    return res


def do_gate(root, mutate):
    lines = []; say = lambda s="": (print(s), lines.append(s))
    J = {}
    say("=" * 110)
    say("PSR1 gate: predictions at the pulsars and the evaluability sum S (no measured value is read)")
    say("kappa = 1/2 FITTED; footings never pooled; a halo is a comparison model only; adopts nothing"
        + ("   [MUTATE: line of sight reversed]" if mutate else ""))
    say("=" * 110)
    pos, P, FL = predictions(root, mutate, 0.0)
    _, Pz, _ = predictions(root, mutate, ZSUN_PRIMARY_KPC)
    okf, wf, wc = k0f(FL, say); J["K0f"] = dict(passed=bool(okf), worst_flux=wf, worst_circulation=wc)
    with open(os.path.join(root, LANE, out_name("psr1_predictions", mutate, ".csv")), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["compilation", "name", "table", "R_kpc", "z_kpc", "dalos_m_s2", "vert_m_s2", "plane_m_s2", "dalos_zsun20.8pc_m_s2"])
        for (comp, name, key), v in sorted(P.items()):
            w.writerow([comp, name, key, f"{v[3]:.5f}", f"{v[4]:.5f}", f"{v[0]:.6e}", f"{v[1]:.6e}", f"{v[2]:.6e}", f"{Pz[(comp, name, key)][0]:.6e}"])
    say(f"\n--- predictions (1e-10 m/s^2) at the primary's kept pulsars, middle upper row: L canonical / L alt / H 1.17e12 / Hfit / N ; sigma")
    for r in pos:
        if r["compilation"] != PRIMARY or r["kept"] != "1": continue
        c = ROWS[2][1]; g = lambda k: P[(PRIMARY, r["name"], k)][0] * 1e10
        say(f"    {r['name']:14s} z {P[(PRIMARY, r['name'], 'N__' + c)][4]:+6.2f} kpc  {g('L_canonical__' + c):+7.3f} {g('L_alt__' + c):+7.3f} "
            f"{g('H_M117__' + c):+7.3f} {g('Hfit__' + c):+7.3f} {g('N__' + c):+7.3f} ; {float(r['sigma_m_s2']) * 1e10:8.3f}")
    for comp in (PRIMARY, BESIDE):
        s_table(pos, P, comp, say, J)
    say("\n--- beside, information: the same with the Sun 20.8 pc above the plane (the primary's own convention)")
    Jz = {}
    for comp in (PRIMARY, BESIDE):
        s_table(pos, Pz, comp, lambda s="": None, Jz)
        say(f"    {comp}: smallest graded S canonical {Jz[f'S_{comp}_canonical']['min_graded']:.3f}, alt {Jz[f'S_{comp}_alt']['min_graded']:.3f}")
    J["zsun_beside"] = {k: v["min_graded"] for k, v in Jz.items()}
    say("\n--- GATE (primary compilation, frozen): " + "; ".join(
        f"{f} {'EVALUABLE' if J[f'S_{PRIMARY}_{f}']['evaluable'] else 'NOT EVALUABLE'} (smallest S {J[f'S_{PRIMARY}_{f}']['min_graded']:.3f})" for f in FOOTINGS))
    say(f"K0(f): {'PASS' if okf else 'FAIL'}")
    J["mutate"] = mutate
    open(os.path.join(root, LANE, out_name("psr1_gate", mutate, ".out")), "w").write("\n".join(lines) + "\n")
    json.dump(J, open(os.path.join(root, LANE, out_name("psr1_gate", mutate, ".json")), "w"), indent=1)
    return 0 if okf else 1


def chi2s(kept, meas, P, comp, foot, census, drop=()):
    out = {}
    for model in ["L"] + MASSES + ["Hfit", "N"]:
        k = key_of(model, foot, census); c = 0.0
        for r in kept:
            if r["name"] in drop: continue
            c += ((meas[(comp, r["name"])] - P[(comp, r["name"], k)][0]) / float(r["sigma_m_s2"])) ** 2
        out[model] = c
    return out


def word_of(Ds):
    if all(d >= D_LINE for d in Ds): return "LAW PREFERRED"
    if all(d <= -D_LINE for d in Ds): return "HALO PREFERRED"
    return "NOT DISTINGUISHED"


def do_grade(root, mfile, tag, mutate):
    lines = []; say = lambda s="": (print(s), lines.append(s))
    J = {"tag": tag, "mutate": mutate}
    pos, P, FL = predictions(root, mutate, 0.0)
    _, Pz, _ = predictions(root, mutate, ZSUN_PRIMARY_KPC)
    meas = {(r["compilation"], r["name"]): float(r["a_m_s2"]) for r in csv.DictReader(open(mfile))}
    gate = json.load(open(os.path.join(root, LANE, "psr1_gate.json")))
    say("=" * 110)
    say(f"PSR1 grade [{tag}]: chi2 of each model, D = chi2_H - chi2_L (positive = the law's field fits better)")
    say("kappa = 1/2 FITTED; footings never pooled; a halo is a comparison model only; adopts nothing"
        + ("   [MUTATE: line of sight reversed]" if mutate else ""))
    say("=" * 110)
    for comp in (PRIMARY, BESIDE):
        kept = [r for r in pos if r["compilation"] == comp and r["kept"] == "1" and (comp, r["name"]) in meas]
        if not kept: continue
        n = len(kept)
        say(f"\n##### {comp}{' (PRIMARY: words are read here)' if comp == PRIMARY else ' (beside, information)'}: {n} pulsars")
        for foot in FOOTINGS:
            ev = gate[f"S_{comp}_{foot}"]["evaluable"]
            say(f"  footing {foot}   gate: {'EVALUABLE' if ev else 'NOT EVALUABLE'} (smallest S {gate[f'S_{comp}_{foot}']['min_graded']:.3f})")
            say(f"    {'census row':22s} chi2/N: L      H(0.85) H(1.01) H(1.17) H(1.38)  Hfit    N     |  D per mass: 0.85   1.01   1.17   1.38  | D vs Hfit  D vs N")
            Dg = []; tab = {}
            for label, census in ROWS + [INFO_ROW]:
                c = chi2s(kept, meas, P, comp, foot, census)
                D = [c[m] - c["L"] for m in MASSES]
                if census != INFO_ROW[1]: Dg += D
                neither = all(c[m] / n > 2 for m in MASSES) and c["L"] / n > 2
                say(f"    {label:22s}        {c['L'] / n:6.2f} " + " ".join(f"{c[m] / n:7.2f}" for m in MASSES)
                    + f" {c['Hfit'] / n:6.2f} {c['N'] / n:6.2f} |           " + " ".join(f"{d:+6.1f}" for d in D)
                    + f" |  {c['Hfit'] - c['L']:+7.1f} {c['N'] - c['L']:+7.1f}" + ("   NEITHER DESCRIBES THE DATA" if neither else ""))
                tab[census] = dict(chi2=c, D=D, neither=bool(neither))
            w = word_of(Dg)
            say(f"    D on the four graded rows and four masses: min {min(Dg):+.2f}, max {max(Dg):+.2f} -> "
                + (f"**{w}**" if ev else f"(information only, footing NOT EVALUABLE; the inequality would read {w})"))
            # leave-one-out
            changes = []; named = {}
            for r0 in kept:
                Dl = []
                for _, census in ROWS:
                    c = chi2s(kept, meas, P, comp, foot, census, drop=(r0["name"],))
                    Dl += [c[m] - c["L"] for m in MASSES]
                wl = word_of(Dl)
                if wl != w: changes.append((r0["name"], wl, min(Dl), max(Dl)))
                if r0["name"] in ("J0437-4715", "J1713+0747"): named[r0["name"]] = (wl, min(Dl), max(Dl))
            say("    leave-one-out: " + ("no single pulsar changes the reading" if not changes else
                "; ".join(f"without {a}: {b} (D {c_:+.1f} to {d_:+.1f})" for a, b, c_, d_ in changes)))
            for k_, v_ in named.items():
                say(f"      without {k_} (sign seen before the grade, blind note 2): {v_[0]} (D {v_[1]:+.1f} to {v_[2]:+.1f})")
            # red-team rows
            rt = {}
            for nm, flag in (("r1 no-parallax distances dropped", "r1"), ("r2 Donlon+2025 exclusion", "r2"), ("r3 distance-disagreement dropped", "r3")):
                drop = tuple(r["name"] for r in kept if r[flag] == "1")
                Dl = []
                for _, census in ROWS:
                    c = chi2s(kept, meas, P, comp, foot, census, drop=drop)
                    Dl += [c[m] - c["L"] for m in MASSES]
                rt[flag] = dict(dropped=list(drop), word=word_of(Dl), Dmin=min(Dl), Dmax=max(Dl))
                say(f"    red-team {nm}: {len(drop)} dropped -> {word_of(Dl)} (D {min(Dl):+.1f} to {max(Dl):+.1f})")
            Dz = []
            for _, census in ROWS:
                c = chi2s(kept, meas, Pz, comp, foot, census)
                Dz += [c[m] - c["L"] for m in MASSES]
            say(f"    beside, Sun 20.8 pc above the plane: {word_of(Dz)} (D {min(Dz):+.1f} to {max(Dz):+.1f})")
            # per-pulsar pulls at the middle upper row
            J[f"{comp}_{foot}"] = dict(n=n, evaluable=bool(ev), word=(w if ev else "NOT EVALUABLE"), inequality_reads=w,
                                       Dmin=min(Dg), Dmax=max(Dg), rows=tab, leave_one_out_changes=changes, named=named,
                                       red_team=rt, zsun_beside=dict(word=word_of(Dz), Dmin=min(Dz), Dmax=max(Dz)))
        c = ROWS[2][1]
        say(f"  per pulsar, middle upper row (1e-10 m/s^2): measured, sigma | pull (meas - model) / sigma for L canonical, L alt, H 1.17e12, Hfit, N")
        for r in kept:
            a = meas[(comp, r["name"])]; sg = float(r["sigma_m_s2"])
            pl = lambda k: (a - P[(comp, r["name"], k)][0]) / sg
            say(f"    {r['name']:14s} {a * 1e10:+9.3f} {sg * 1e10:8.3f} | {pl('L_canonical__' + c):+6.2f} {pl('L_alt__' + c):+6.2f} "
                f"{pl('H_M117__' + c):+6.2f} {pl('Hfit__' + c):+6.2f} {pl('N__' + c):+6.2f}")
    say("\n--- WORDS (primary): " + "; ".join(f"{f}: {J[f'{PRIMARY}_{f}']['word']}" for f in FOOTINGS if f"{PRIMARY}_{f}" in J))
    open(os.path.join(root, LANE, out_name(f"psr1_grade_{tag}", mutate, ".out")), "w").write("\n".join(lines) + "\n")
    json.dump(J, open(os.path.join(root, LANE, out_name(f"psr1_grade_{tag}", mutate, ".json")), "w"), indent=1, default=str)
    return 0


def main(argv):
    a = [x for x in argv[1:] if x != "--mutate-los"]; mutate = "--mutate-los" in argv
    if len(a) == 2 and a[1] == "gate":
        return do_gate(a[0], mutate)
    if len(a) == 4 and a[1] == "grade":
        return do_grade(a[0], a[2], a[3], mutate)
    raise SystemExit(__doc__)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
