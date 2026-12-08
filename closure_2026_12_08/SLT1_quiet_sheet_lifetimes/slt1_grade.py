"""SLT1 stage B grade: structure rows (from SLT1_SOURCES.md) against slt1.json; writes slt1_grade.out/json, SLT1.lean,
SLT1_MUTATE.lean.   python3 -I -B slt1_grade.py
kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "slt1.json")))
KB, MH, YR, PC = 1.380649e-23, 1.6735575e-27, 3.15576e7, 3.0857e16
def cs(T): return math.sqrt(KB * T / (2.33 * MH))
def c2_at(f, n):   # log-linear interpolation of c*^2 on the stage-A grid
    g = J[f]["grid"]; xs = [math.log10(r["nH2"]) for r in g]; ys = [(r["cstar_kms"] * 1e3) ** 2 for r in g]
    x = math.log10(n)
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            t = (x - xs[i]) / (xs[i + 1] - xs[i]); return ys[i] + t * (ys[i + 1] - ys[i])
    if x > xs[-1]: return ys[-1]   # above the grid: c*^2 falls with density, so the 1e6 value is an upper bound
    raise ValueError(n)
K = J["k_per_m"]
# rows: name, n_H2, T_kin, sigma_NT (m/s; upper value consistent with the source), sheet (0 no, 1 contested/open, 2 established),
#       B_ok (B not in-plane-protecting: 1 yes / inferred, 0 no / unknown-protective), lifetime_yr, lifetime_measured (bool)
ROWS = [
 ("Musca striated sheet (TT18 reading); sheet sigma_NT not measured", 1e3, 10, None, 1, 1, 2.7e6, False),
 ("Musca strands (Bonne+20b) at 15 K; sigma_NT not in source", 1e3, 15, None, 1, 1, None, False),
 ("Musca crest (Bonne+20b, Hacar+16), filament/cylinder", 1e4, 10, cs(10), 0, 1, 3e5, False),
 ("Taurus B211 crest (Palmeirim+13)", 4.5e4, 10, 0.61 * cs(10), 0, 1, 1.5e6, False),
 ("Taurus ambient sheet (Shimajiri+19), density assumed", 1e3, 10, None, 1, 0, None, False),
 ("B5 filaments (Schmiedeke+21)", 1.5e6, 9, 0.10e3, 0, 1, None, False),
 ("Prestellar cores, number ratio (Enoch+08)", 2e4, 10, 0.1e3, 0, 1, 4.5e5, True),
 ("Prestellar cores, number ratio (Konyves+15, median)", 4e4, 10, 0.1e3, 0, 1, 7.5e5, True),
 ("Prestellar cores, number ratio (Konyves+15, >~1e4)", 1e4, 10, 0.1e3, 0, 1, 1.4e6, True),
]
OUT = []; RES = {}; LEAN = {}
def P(s=""): print(s); OUT.append(s)
for f in ("canonical", "alt"):
    P(f"== {f} ==")
    rs = []
    for nm, n, T, s, sheet, bok, life, meas in ROWS:
        c2 = c2_at(f, n); sig = s if s is not None else 0.0
        a2 = cs(T) ** 2 + sig ** 2; m = a2 - c2
        tgv = 1 / (K * math.sqrt(c2 - a2)) / YR if c2 > a2 else math.inf
        sstab = math.sqrt(max(c2 - cs(T) ** 2, 0)) / 1e3
        regime = c2 > a2 and s is not None
        contra = sheet == 2 and regime and bok == 1 and meas and life is not None and life > 3 * tgv
        r = dict(name=nm, nH2=n, T=T, sigmaNT_kms=None if s is None else s / 1e3, cstar_kms=math.sqrt(c2) / 1e3, sigma_stab_kms=sstab,
                 margin_kms2=m / 1e6, tg_yr=tgv, unstable_regime=regime, sheet=sheet, B_not_protecting=bok, lifetime_yr=life,
                 lifetime_measured=meas, life_over_3tg=None if (life is None or tgv == math.inf) else life / (3 * tgv), contradicts=contra)
        rs.append(r)
        P(f"  {nm}: c* {r['cstar_kms']:.3f}, sigma_stab {sstab:.3f} km/s, margin {m / 1e6:+.4f} (km/s)^2, t_g {tgv:.3g} yr; "
          f"sheet {['no', 'open', 'yes'][sheet]}, lifetime {life} ({'MEASURED' if meas else 'modelled/none'}); contradicts: {contra}")
        LEAN.setdefault(f, []).append((sheet, int(regime), bok, int(meas), int(life if life else 0), int(math.ceil(3 * tgv)) if tgv < math.inf else 10 ** 12,
                                       int(round(m))))
    anyc = any(r["contradicts"] for r in rs)
    # CANNOT BE DECIDED: a candidate meeting every condition except exactly one open one
    def opens(r):
        o = []
        if r["sheet"] == 1: o.append("geometry")
        if r["sigmaNT_kms"] is None: o.append("sigma_NT")
        if not r["lifetime_measured"]: o.append("lifetime")
        return o
    def failed(r):
        return r["sheet"] == 0 or (r["sigmaNT_kms"] is not None and not r["unstable_regime"]) or r["B_not_protecting"] == 0
    one_open = [r["name"] for r in rs if not failed(r) and len(opens(r)) == 1]
    word = "PREDICTION CONTRADICTED" if anyc else ("CANNOT BE DECIDED WITH DATA IN HAND" if one_open else "PREDICTION NOT CONTRADICTED")
    P(f"  candidates not failed: " + "; ".join(f"{r['name']} (open: {', '.join(opens(r))})" for r in rs if not failed(r)))
    P(f"  WORD {f}: {word}")
    RES[f] = dict(rows=rs, word=word, one_open=one_open)
for f in ("canonical", "alt"):   # information: if the crest's sigma_NT <= c_s held in the sheet
    for T in (10, 15):
        m = cs(T) ** 2 * 2 - c2_at(f, 1e3); P(f"  info {f}: Musca sheet at 1e3, {T} K, sigma_NT = c_s: margin {m / 1e6:+.4f} (km/s)^2, t_g {1 / (K * math.sqrt(-m)) / YR if m < 0 else math.inf:.3g} yr")
json.dump(RES, open(os.path.join(HERE, "slt1_grade.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "slt1_grade.out"), "w").write("\n".join(OUT) + "\n")
# Lean
mg = {f: J[f]["margin_m2s2"] for f in ("canonical", "alt")}
body = """-- SLT1: margin rows and structure rows (written by slt1_grade.py from slt1.json / slt1_grade.json).
-- Margin = round(c_s^2 + sigma_NT^2 - c*^2) in (m/s)^2 at the frozen sheet density, n 0.7, T* 4.22e-26.
-- Structure row = (sheet 0/1/2, unstable regime, B not protecting, lifetime measured, lifetime yr, ceil(3 t_g) yr, margin).
-- Contradiction needs sheet = 2 (established), regime, B, measured, lifetime > 3 t_g. Footings never pooled.
-- kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing.
def contradicts (p : Nat × Nat × Nat × Nat × Nat × Nat × Int) : Bool :=
  decide (p.1 = 2) && decide (p.2.1 = 1) && decide (p.2.2.1 = 1) && decide (p.2.2.2.1 = 1) && decide (p.2.2.2.2.2.1 < p.2.2.2.2.1)
"""
thm = ""
for f in ("canonical", "alt"):
    F = f.capitalize()
    for s in ("0.0", "0.1", "0.2", "0.5"):
        v = int(round(mg[f][s])); tag = s.replace(".", "")
        body += f"def margin{F}_{tag} : Int := {v}\n"
        thm += f"theorem sign{F}_{tag} : margin{F}_{tag} {'< 0' if v < 0 else '> 0'} := by decide\n"
    body += f"def rows{F} : List (Nat × Nat × Nat × Nat × Nat × Nat × Int) := [" + ", ".join(f"({a}, {b}, {c}, {d}, {e}, {g}, {h})" for a, b, c, d, e, g, h in LEAN[f]) + "]\n"
    thm += f"theorem none_contradicts_{f} : rows{F}.all (fun p => !contradicts p) = true := by decide\n"
open(os.path.join(HERE, "SLT1.lean"), "w").write(body + thm)
open(os.path.join(HERE, "SLT1_MUTATE.lean"), "w").write(body + "-- PLANTED FALSE: canonical sigma_NT 0.2 margin claimed negative (sheet unsupported). Must not compile.\n"
     "theorem planted : marginCanonical_02 < 0 := by decide\n")
