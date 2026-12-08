"""CDR1: try the 31 frozen formulas (CDR1_CRITERIA.md section 3) for R = Omega_c / Omega_b from the dark-energy
sector, per footing; landing test, words, MUTATE, Lean integer twins. Run once: nice -n 10 python3 -I -B cdr1.py
Information only; adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import json, math
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
c, G, Mpc = 299792458.0, 6.67430e-11, 3.0856775814913673e22
SIG, BAND = 0.065, 0.130
FOOT = {"canonical": dict(ob=0.02236, oc=0.1209, h=0.674, a0=9.3603e-11, Rfit=5.410),
        "alt": dict(ob=0.02234, oc=0.1209, h=0.674, a0=1.1312e-10, Rfit=5.412)}
SVALS = [("1/(2pi)", 1 / (2 * sp.pi)), ("1/2", sp.Rational(1, 2)), ("1", sp.Integer(1)), ("2", sp.Integer(2)),
         ("2pi", 2 * sp.pi)]

# symbolic forms
Om, Ob, OL, A, s, kap, y = sp.symbols("Omega_m Omega_b Omega_L A s kappa_eff y", positive=True)  # A = a0/(c H0)
nu = sp.Rational(1, 2) + sp.sqrt(sp.Rational(1, 4) + 1 / y)
P1_hub = 2 * s * A / Ob - 1                       # (1/2) Om H0 c = s a0
P1_dS = 2 * s * A * sp.sqrt(OL) / Ob - 1          # (1/2) Om H0 c / sqrt(OL) = s a0
P2_eq = sp.Eq(Om, 2 * s * kap * sp.sqrt(3 * (1 - Om) / (8 * sp.pi)))
P2_sol = [r for r in sp.solve(sp.Eq(Om**2, (2 * s * kap)**2 * 3 * (1 - Om) / (8 * sp.pi)), Om)]
P3_hub = (nu - 1).subs(y, Ob / (2 * s * A))
P3_dS = (nu - 1).subs(y, Ob / (2 * s * A * sp.sqrt(OL)))
SYM = {"P1_hubble": str(P1_hub), "P1_deSitter": str(P1_dS), "P2_roots": [str(r) for r in P2_sol],
       "P3_hubble": str(sp.simplify(P3_hub)), "P3_deSitter": str(sp.simplify(P3_dS)),
       "P4": "f * Omega_L / Omega_b", "P5": "1 + R = 9 pi^2/16 (turnaround EdS) or 18 pi^2 (virial)"}

out, lines = {"symbolic": SYM, "footings": {}}, []
for name, F in FOOT.items():
    H0 = 100 * F["h"] * 1e3 / Mpc
    ob_, om_ = F["ob"] / F["h"]**2, (F["ob"] + F["oc"]) / F["h"]**2
    oL_ = 1 - om_
    rho_crit = 3 * H0**2 / (8 * math.pi * G)
    a0_k12 = 0.5 * c * math.sqrt(G * rho_crit * oL_)
    k1 = abs(a0_k12 / 9.3603e-11 - 1) < 0.01
    A_ = F["a0"] / (c * H0)
    kap_ = F["a0"] / (c * math.sqrt(G * rho_crit * oL_))
    sub = {Ob: ob_, OL: oL_, A: A_, kap: kap_}
    rows = []
    def add(pid, label, prim, val, second=None):
        val = float(val)
        rows.append(dict(id=pid, formula=label, primary=prim, R=round(val, 4),
                         land=abs(val - F["Rfit"]) <= BAND, land_mut=abs(val - 2 * F["Rfit"]) <= BAND,
                         **({"second": second} if second else {})))
    for sl, sv in SVALS:
        for rad, ex in (("hubble", P1_hub), ("deSitter", P1_dS)):
            v = ex.subs(sub).subs(s, sv)
            add("P1", f"s={sl},{rad}", sl == "1" and rad == "hubble", sp.N(v),
                {"Omega_m_pred": round(float(sp.N((v + 1) * ob_)), 4), "Omega_m_fit": round(om_, 4)})
    for sl, sv in SVALS:
        roots = [sp.N(r.subs(sub).subs(s, sv)) for r in P2_sol]
        r = [x for x in roots if x.is_real and 0 < x < 1][0]
        assert abs(float(r) - float(sp.N(2 * sv * kap_ * sp.sqrt(3 * (1 - r) / (8 * sp.pi))))) < 1e-9
        add("P2", f"s={sl}", sl == "1", sp.N(r / ob_ - 1), {"Omega_m_pred": round(float(r), 4)})
    for sl, sv in SVALS:
        for rad, ex in (("hubble", P3_hub), ("deSitter", P3_dS)):
            add("P3", f"s={sl},{rad}", sl == "1" and rad == "hubble", sp.N(ex.subs(sub).subs(s, sv)))
    for fl, fv in (("kappa", 0.5), ("kappa^2", 0.25)):
        add("P4", f"f={fl}", fl == "kappa", fv * oL_ / ob_)
    ta, vir = sp.N(9 * sp.pi**2 / 16), sp.N(18 * sp.pi**2)
    add("P5", "1+R=9pi^2/16", True, ta - 1)
    add("P5", "R=9pi^2/16", False, ta)
    add("P5", "1+R=18pi^2", False, vir - 1)
    add("P5", "R=18pi^2", False, vir)
    assert len(rows) == 31
    nland = sum(r["land"] for r in rows)
    prim_land = [r for r in rows if r["primary"] and r["land"]]
    word = "COINCIDENCE ONLY" if nland else "NO ROUTE ON RECORD"
    if prim_land:
        word = "CANDIDATE (needs second number; see RESULT)"
    nmut = sum(r["land_mut"] for r in rows)
    word_mut = "COINCIDENCE ONLY" if nmut else "NO ROUTE ON RECORD"
    out["footings"][name] = dict(inputs=dict(Omega_b=round(ob_, 5), Omega_L=round(oL_, 5), A=round(A_, 5),
                                 kappa_eff=round(kap_, 5), a0_kappa_half=a0_k12), K1=k1, rows=rows,
                                 n_land=nland, primaries_landing=[r["formula"] for r in prim_land], word=word,
                                 mutate=dict(n_land=nmut, word=word_mut, changed=(word_mut != word)))
    lines.append(f"== {name}: Omega_b {ob_:.5f} Omega_L {oL_:.5f} a0/(cH0) {A_:.5f} kappa_eff {kap_:.5f} "
                 f"K1 {'PASS' if k1 else 'FAIL'} (a0 at kappa 1/2 = {a0_k12:.4e})")
    for r in rows:
        lines.append(f"  {r['id']} {'*' if r['primary'] else ' '} {r['formula']:<22} R = {r['R']:10.4f}  "
                     f"{'LAND' if r['land'] else '-'}{'  ' + json.dumps(r['second']) if 'second' in r else ''}")
    lines.append(f"  landings {nland} of 31; primaries landing {[r['formula'] for r in prim_land]}; WORD {word}; "
                 f"MUTATE landings {nmut} word {word_mut}")
p = 2 * BAND / (5.41 * math.log(30))
out["look_elsewhere"] = dict(formulas=31, p_per_formula=round(p, 5), expected_chance_landings=round(31 * p, 3))
lines.append(f"look-elsewhere: 31 formulas, p {p:.5f}, expected chance landings {31 * p:.3f}")
ws = {f["word"] for f in out["footings"].values()}
out["lane_word"] = ("COINCIDENCE ONLY" if any(f["n_land"] for f in out["footings"].values())
                    else "NO ROUTE ON RECORD") if not any("CANDIDATE" in w for w in ws) else "CANDIDATE"
lines.append(f"LANE WORD: {out['lane_word']}")
# Lean integer twins (x 1e4): primaries' |R - Rfit| <= BAND
lean = []
for name, f in out["footings"].items():
    for r in f["rows"]:
        if r["primary"]:
            lean.append((name, r["id"], round(r["R"] * 1e4), round(FOOT[name]["Rfit"] * 1e4), r["land"]))
out["lean"] = lean
json.dump(out, open(HERE / "cdr1.json", "w"), indent=1)
open(HERE / "cdr1.out", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

def lean_file(op, title, flip=False):
    h = [f"-- {title}, generated by cdr1.py from the primaries (values x 1e4, integers).",
         f"def land (r f : Int) : Bool := decide (r - f {op} 1300) && decide (f - r {op} 1300)"]
    for i, (n, pid, r, f, ld) in enumerate(lean):
        ld = (not ld) if (flip and i == 0) else ld
        h.append(f"theorem {pid}_{n} : land ({r}) ({f}) = {'true' if ld else 'false'} := by decide")
    nl = sum(1 for x in lean if x[4])
    h.append(f"theorem primary_landing_count : ([{', '.join(f'land ({r}) ({f})' for _, _, r, f, _ in lean)}].filter id).length = {nl} := by decide")
    return "\n".join(h) + "\n"
open(HERE / "CDR1.lean", "w").write(lean_file("≤", "CDR1 certificate"))
# departure D1 (after the first run): reversing the inequality cannot fail when no primary lands (all false either
# way), so the mutant instead claims the first primary (P1 canonical) lands.
open(HERE / "CDR1_MUTATE.lean", "w").write(lean_file("≤", "CDR1 MUTANT (claims P1 canonical lands; must fail)", flip=True))
