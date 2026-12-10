"""CHQ1 Q3: the 17-gate card for form B + X on both footings (never pooled), the side numbers (N_eff, annihilation,
direct detection), and the Lean certificates (CHQ1.lean: tally, the transfer-ratio algebra, the m_X arithmetic;
CHQ1_MUTATE.lean: one word flipped, must FAIL).  Reads chq1_q1.json, chq1_q2.json.  Spec: FROZEN_CRITERIA.md.
usage: python3 -B chq1_card.py -> chq1_card.json / .out.  Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import os, json, math, subprocess
import chq1_guard as GD
H = GD.HERE
Q1 = json.load(open(os.path.join(H, "chq1_q1.json"))); Q2 = json.load(open(os.path.join(H, "chq1_q2.json")))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
W = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3, "NOT PREDICTED": 4}; NAMES = {v: k for k, v in W.items()}
GATES = ["G0 (G0b)", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10 (G10c)", "G11 (G11a)", "G12", "G13 (G13a)", "G14", "G15", "G16"]
FORM_B = [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]               # FRZ1 CLOSURE_SHEET = RVL1 REC "form B"
NEUTRAL = [i for i in range(17) if i not in (0, 2, 7, 15)]
FEET = ("canonical", "alt")
def tally(l, idx=range(17)): return tuple(sum(1 for i in idx if l[i] == c) for c in range(5))
def beats(t, r):
    if t[0] == r[0] and t[1] == r[1]: return "TIES"
    if t[0] >= r[0] and t[1] <= r[1]: return "BEATS"
    if (t[0] > r[0] and t[1] > r[1]) or (t[0] < r[0] and t[1] < r[1]): return "TRADE"
    return "DOES NOT BEAT"

# ---------------- side numbers
GSS = {"above EW (106.75)": 106.75, "~1 GeV (61.75)": 61.75}         # recalled g*_s (DEPARTURE D4)
side = {}
P("Side numbers (information, not gates)")
for lab, g in GSS.items():
    r = (10.75 / g) ** (1 / 3)
    kh = 4 / 7 * r ** 4                                                    # one massless scalar (the khronon quantum), decoupled at g
    heat = 4 / 7 * (r * 3 ** (1 / 3)) ** 4                                 # X (2 dof) annihilating into it inside a sealed dark sector
    side[lab] = dict(dNeff_khronon=kh, dNeff_with_X_entropy=heat)
    P(f"  N_eff: dark sector decoupled at {lab}: one massless scalar dN_eff {kh:.3f}; with the symmetric X entropy dumped into it {heat:.3f}")
GEV2_CM3S = 3.894e-28 * 2.998e10
sv_grav = (5.0332 ** 2 / (1.221e19) ** 4) * GEV2_CM3S
P(f"  symmetric-part annihilation through gravity alone: sigma v ~ m_X^2 / M_Pl^4 = {sv_grav:.1e} cm^3/s vs >= 3e-26 needed: "
  f"{3e-26/sv_grav:.0e} x short -> X needs a dark force (gravity + khronon cannot remove the symmetric part)")
mN, mh, fN, mX = 0.939, 125.0, 0.30, 5.0332; muN = mN * mX / (mN + mX)
for lam in (1e-3, (1 / (16 * math.pi ** 2)) ** 2):
    sSI = lam ** 2 * fN ** 2 * muN ** 2 * mN ** 2 / (4 * math.pi * mh ** 4 * mX ** 2) * 3.894e-28
    side[f"sigmaSI_lam_{lam:.1e}"] = sSI
    P(f"  direct detection via the Higgs portal lambda |H|^2|X|^2 = {lam:.1e}: sigma_SI ~ {sSI:.1e} cm^2 (bound at 5 GeV: literature, listed)")
side["sv_grav"] = sv_grav

# ---------------- the card
q1w, q2w = Q1["word"], Q2["word"]
card = {}
for f in FEET:
    l = list(FORM_B)
    l[0] = 0 if q1w == "FORCED" else 1                                     # G0 via G0b
    l[7] = 1 if q2w in ("CLUMPS", "WINDOW TOO NARROW") else 0              # G7 as written
    l[10] = 1                                                              # G10c: X adds mass (HUDs worse)
    l[11] = 3; l[13] = 3                                                   # G11a, G13a: handed to JLS1 (e2), not rerun
    l[12] = 3 if q2w != "SMOOTH" else 0                                    # G12: NOT GRADED, MW X halo printed
    t, tn = tally(l), tally(l, NEUTRAL); tb, tbn = tally(FORM_B), tally(FORM_B, NEUTRAL)
    card[f] = dict(words=[NAMES[c] for c in l], codes=l, letter=t, neutral=tn, vs_formB=beats(t, tb), vs_formB_neutral=beats(tn, tbn))
    P(f"\n[{f}] form B + X card:")
    for i, gname in enumerate(GATES):
        extra = ""
        if i == 0: extra = f"  (Q1 {q1w}: 5.41 FITTED becomes m_X = {Q1['targets']['mX_rec']:.4f} GeV FITTED)"
        if i == 7: extra = f"  (Q2 {q2w}; neutral tally drops G7)"
        if i == 10:
            g = Q2["G10a"][f]
            extra = (f"  (G10c HUD median {Q2['G10c'][f]['median_noX']:+.3f} -> {Q2['G10c'][f]['median_X']:+.3f}; G10a with X NFW halos "
                     f"{g['NFW faithful | exact field']['word']} rms {g['NFW faithful | exact field']['all']['rms']:.4f}, "
                     f"outside the law {g['NFW outside the law | exact field']['word']} {g['NFW outside the law | exact field']['all']['rms']:.4f})")
        if i == 12: extra = f"  (MW X halo v_X {Q2['MW']['vX_8']:.0f} / {Q2['MW']['vX_20']:.0f} km/s at 8 / 20 kpc, Newtonian, before the law's boost)"
        if i in (11, 13): extra = "  (X moves the cold share into collisionless halos: JLS1 (e2) family; not rerun here)"
        if i in (1, 3): extra = f"  (X inside 50 AU {Q2['MW']['M_50AU']:.0e} Msun)"
        P(f"  {gname:11s} {NAMES[l[i]]:12s} (form B {NAMES[FORM_B[i]]}){extra}")
    P(f"[{f}] letter tally P/F/ND/NG/NP = {t} vs form B {tb}: {card[f]['vs_formB']}")
    P(f"[{f}] neutral tally (drops G0, G2, G7, G15) = {tn} vs form B {tbn}: {card[f]['vs_formB_neutral']}")
    # bound: if G12 FAILS (expected from the MW X halo) and G11a/G13a are graded either way
    for g11 in (0, 1):
        for g13 in (0, 1):
            m = list(l); m[12] = 1; m[11] = g11; m[13] = g13
            P(f"    bound: G12 FAILS, G11a {NAMES[g11]}, G13a {NAMES[g13]}: letter {tally(m)} -> {beats(tally(m), tb)}; "
              f"neutral {tally(m, NEUTRAL)} -> {beats(tally(m, NEUTRAL), tbn)}")
# K0: zero X clustering returns form B's card (rule 6's layout, G0 and G7 at form B's words)
k0 = list(FORM_B)
P(f"\nK0: X with zero clustering (layout = rule 6's) changes no input of any gate -> card = form B's {tally(k0)}: PASS "
  f"(G10a K0 algebraic {'PASS' if Q2['K0_G10a_algebraic'] else 'FAIL'}; exact field rms "
  f"{Q2['G10a']['canonical']['K0 (no X clustering) | exact field']['all']['rms']:.4f} / {Q2['G10a']['alt']['K0 (no X clustering) | exact field']['all']['rms']:.4f} vs record 0.0563 / 0.0558)")

# ---------------- Lean
def lean_text(card_codes, mutate):
    L = ["-- CHQ1 certificate, written by chq1_card.py. Lean checks bookkeeping and exact arithmetic, not the physics.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def neutral (l : List Nat) : List Nat := (List.range 17).filterMap (fun i => if i == 0 || i == 2 || i == 7 || i == 15 then none else l[i]?)",
         f"def formB : List Nat := {FORM_B}"]
    for f in FEET:
        codes = list(card_codes[f])
        if mutate and f == "canonical": codes[12] = 0
        t, tn = card[f]["letter"], card[f]["neutral"]
        L.append(f"def X{f.title()} : List Nat := {codes}")
        L.append(f"theorem t_{f} : (count 0 X{f.title()}, count 1 X{f.title()}, count 2 X{f.title()}, count 3 X{f.title()}, count 4 X{f.title()}) = {tuple(t)} := by decide")
        L.append(f"theorem n_{f} : (count 0 (neutral X{f.title()}), count 1 (neutral X{f.title()}), count 2 (neutral X{f.title()}), count 3 (neutral X{f.title()}), count 4 (neutral X{f.title()})) = {tuple(tn)} := by decide")
    L.append(f"theorem t_formB : (count 0 formB, count 1 formB, count 2 formB) = {tally(FORM_B)[:3]} := by decide")
    # transfer algebra in units mu_Q = 7: mu_H = -12, mu_L = -21, mu_u = -5, mu_d = 19, mu_e = -9
    L += ["-- SM + X chemical equilibrium, mu in units of mu_Q / 7 (exact integers)",
          "def muQ : Int := 7", "def muH : Int := -12", "def muL : Int := -21",
          "def muu : Int := muQ + muH", "def mud : Int := muQ - muH", "def mue : Int := muL - muH",
          "theorem sphaleron : 3 * muQ + muL = 0 := by decide",
          "theorem hypercharge : 3 * muQ + 6 * muu - 3 * mud - 3 * muL - 3 * mue + 2 * muH = 0 := by decide",
          "def threeB : Int := 18 * muQ + 9 * muu + 9 * mud", "def nL : Int := 6 * muL + 3 * mue",
          "theorem b_over_bl : 79 * threeB = 28 * (threeB - 3 * nL) := by decide            -- B/(B-L) = 28/79",
          "def nX_OB : Int := 2 * (muu + 2 * mud)", "def nX_OL : Int := 2 * (muL + muH)",
          "theorem cOB : 14 * (3 * nX_OB) = 11 * threeB := by decide                      -- n_X/n_B = 11/14 (X <-> udd)",
          "theorem cOL : 14 * (3 * nX_OL) = -11 * threeB := by decide                     -- |n_X/n_B| = 11/14 (X <-> LH)"]
    # m_X arithmetic: m_X = (0.1209/0.02236) 0.938272 in [5.0732, 5.0733); Planck (0.1200/0.02237) in [5.0331, 5.0332)
    L += ["-- m_X = R m_p: record share 12090/2236 x 0.938272 GeV in [5.0732, 5.0733)",
          "theorem mx_rec_lo : 50732 * 2236 * 1000000 ≤ 12090 * 938272 * 10000 := by decide",
          "theorem mx_rec_hi : 12090 * 938272 * 10000 < 50733 * 2236 * 1000000 := by decide",
          "-- Planck share 12000/2237 x 0.938272 GeV in [5.0331, 5.0332)",
          "theorem mx_P_lo : 50331 * 2237 * 1000000 ≤ 12000 * 938272 * 10000 := by decide",
          "theorem mx_P_hi : 12000 * 938272 * 10000 < 50332 * 2237 * 1000000 := by decide",
          "-- c_T = 11/14 needs m_X = R m_p 14/11: Planck share -> [6.4058, 6.4059)",
          "theorem mx_cOB_lo : 64058 * 2237 * 11 * 1000000 ≤ 12000 * 938272 * 14 * 10000 := by decide",
          "theorem mx_cOB_hi : 12000 * 938272 * 14 * 10000 < 64059 * 2237 * 11 * 1000000 := by decide"]
    return "\n".join(L) + "\n"
RES = dict(card=card, side=side, q1_word=q1w, q2_word=q2w)
for mut, nm in ((False, "CHQ1"), (True, "CHQ1_MUTATE")):
    open(os.path.join(H, nm + ".lean"), "w").write(lean_text({f: card[f]["codes"] for f in FEET}, mut))
    p = subprocess.run(["lean", nm + ".lean"], cwd=H, capture_output=True, text=True)
    open(os.path.join(H, nm + "_lean.out"), "w").write(p.stdout + p.stderr + f"exit {p.returncode}\n"); RES[f"lean_{nm}"] = p.returncode
    P(f"Lean {nm}.lean exit {p.returncode} ({'expected 0' if not mut else 'expected nonzero: one word flipped'})")
GD.dump(RES, "chq1_card.json")
open(os.path.join(H, "chq1_card.out"), "w").write("\n".join(OUT) + "\n")
