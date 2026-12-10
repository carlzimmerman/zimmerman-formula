"""KSD1 card: KMS1's 17-gate card rerun with KSD1's own-clock criterion (FROZEN_CRITERIA.md, committed alone first).
KMS1's definitions are executed read-only from its own file (everything above its "RES = dict(" line), then the motion
key is wrapped: S = 1 wherever Lambda_N(r) = 2 G M / [r (v^2 + c_K^2)] >= 1 (the captured-core upper bound).
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 -B ksd1_card.py [--mutate]
  --mutate : m1, c_K -> 1000 km/s (every body subsonic; the criterion must bite).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, time
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KMS = os.path.join(REPO, "closure_2026_12_09/KMS1_motion_screen_two_dr4_outcomes")
MUTK = "--mutate" in sys.argv
src = open(os.path.join(KMS, "kms1.py")).read()
head = src[:src.index("RES = dict(mutate=MUT")]
sys.argv = [a for a in sys.argv if a != "--mutate"]          # KMS1's own --mutate flag stays off
ns = {"__file__": os.path.join(KMS, "kms1.py"), "__name__": "kms1_defs"}
exec(compile(head, os.path.join(KMS, "kms1.py"), "exec"), ns)
M = ns["M"]; G, MSUN, KMS_ = ns["G"], ns["MSUN"], ns["KMS"]
FOOT, A0, ROWS = ns["FOOT"], ns["A0"], ns["ROWS"]
CK_MAIN = {"canonical": 0.834, "alt": 0.895}                  # km/s, mu_K = 0 (KFR1 / MVS2)
CK_P9 = {"canonical": 4.9e-5, "alt": 5.3e-5}
CK_USE = {f: (1000.0 if MUTK else CK_MAIN[f]) for f in FOOT}
STATE = {"foot": "canonical", "core": True, "granted": 0, "tested": 0}

def lam_N(r, Mb, v_kms, foot):
    w2 = (v_kms * KMS_) ** 2 + (CK_USE[foot] * KMS_) ** 2
    return 2 * G * np.asarray(Mb, float) * MSUN / (np.asarray(r, float) * w2)

_kx = M.key_x
def key_x_crit(f, ctx, a0):
    x = _kx(f, ctx, a0)
    if f.get("key") != "Mv" or not STATE["core"]: return x
    v = ns["BODY"]["v"]
    lam = lam_N(ctx["r"], ctx["M"], v, f["foot"])
    own = np.broadcast_to((lam >= 1.0) | (v < CK_USE[f["foot"]]), np.shape(x))   # D1: subsonic branch (A6)
    STATE["granted"] += int(np.sum(own)); STATE["tested"] += int(np.size(own))
    return np.where(own, np.inf, x)
M.key_x = key_x_crit

_alpha0 = ns["alpha_eff"]
ALPHA_VERBATIM = {}
def alpha_eff_crit(su, scr, foot, a0x, v=ns["V_SUN"]):
    a1, a2v = _alpha0(su, scr, foot, a0x, v)                  # verbatim KMS1 formula (S at R_SUN through the criterion)
    lam = float(lam_N(ns["R_SUN"], 1.0, v, foot))
    a2 = 0.0 if (STATE["core"] and (lam >= 1.0 or v < CK_USE[foot])) else a2v      # frozen: inside a granted own clock no frame dependence
    ALPHA_VERBATIM["last"] = dict(a2_verbatim=a2v, lam_RSUN=lam)          # the card calls alpha_eff once
    return a1, a2
ns["alpha_eff"] = alpha_eff_crit

def P(s): M.P(s)
P(f"KSD1 card{' MUTATE m1 (c_K = 1000 km/s)' if MUTK else ''}: KMS1's card with the own-clock criterion. kappa = 1/2 and 5.41 FITTED; footings never pooled")
for f in FOOT:
    P(f"  [{f}] Lambda_N at 229.8 km/s: Sun R_SUN {float(lam_N(ns['R_SUN'], 1.0, 229.8, f)):.3g}, Mercury {float(lam_N(0.387 * M.AU, 1.0, 229.8, f)):.3g}; "
      f"pair 1.5 Msun 2 kAU {float(lam_N(2e3 * M.AU, 1.5, 229.8, f)):.3g}; Pal 4 3e4 Msun 1 pc at 50 km/s {float(lam_N(M.PC, 3e4, 50.0, f)):.3g}; c_K {CK_USE[f]} km/s")

OUT = dict(mutate=MUTK, ck=CK_USE, cards={}, form_B={}, words={})
better = lambda t, fb: t[0] > fb[0] and t[1] <= fb[1]
KMSJ = json.load(open(os.path.join(KMS, "kms1.json")))
for f in FOOT:
    fb = M.evaluate(M.FORM_B, f); g2 = ns["g2_both"](M.FORM_B["scr"], f, A0[f])
    FB = {}
    for oc in ("B", "N"):
        rr = dict(fb["row"]); rr["G2"] = g2[oc]; FB[oc] = M.tally(tuple(rr[k] for k in ROWS))
    OUT["form_B"][f] = FB
    P(f"  [{f}] form B: (B) {FB['B']} (N) {FB['N']}")
    cards = []
    for tau in ns["TAUS"]:
        for comb in ("R", "P"):
            STATE["granted"] = 0; STATE["tested"] = 0
            c = ns["card"](tau, comb, f); n = c["num"]
            kc = next(k for k in KMSJ["cards"][f] if k["tau"] == tau and k["comb"] == comb)
            same = all(tuple(c["out"][oc]["tally"]) == tuple(kc["out"][oc]["tally"]) for oc in ("B", "N"))
            av = [ALPHA_VERBATIM.pop("last")] if "last" in ALPHA_VERBATIM else []
            rec = dict(tau=tau, comb=comb, B=c["out"]["B"]["tally"], N=c["out"]["N"]["tally"], rowN=c["out"]["N"]["row"],
                       rowB=c["out"]["B"]["row"], same_as_KMS1=same, kms1_B=kc["out"]["B"]["tally"], kms1_N=kc["out"]["N"]["tally"],
                       granted_points=STATE["granted"], tested_points=STATE["tested"], G1=n["G1_park"], planets=max(n["planets"].values()),
                       S4=n["G2"]["S4"], EXT=n["G2"]["EXT"], chi2=n["G2"]["chi2"], pal4=n["pal4_maxS"], a1=n["alpha1_eff"], a2=n["alpha2_eff"],
                       a2_verbatim=av[-1]["a2_verbatim"] if av else None)
            cards.append(rec)
            P(f"  [{f}] {comb}-{tau}: (B) {rec['B']} (N) {rec['N']} | KMS1 (B) {tuple(rec['kms1_B'])} (N) {tuple(rec['kms1_N'])} same {same}; "
              f"own-clock points {rec['granted_points']}/{rec['tested_points']}; G1 {rec['G1']:.3g}; planets {rec['planets']:.3g}; "
              f"S4 {rec['S4']:.4f} EXT {rec['EXT']:.4f}; Pal4 {rec['pal4']:.3g}; a1 {rec['a1']:.2e} a2 {rec['a2']:.2e} (verbatim {rec['a2_verbatim']:.2e})")
    OUT["cards"][f] = cards
    for oc in ("B", "N"):
        ts = [(c["comb"] + "-" + c["tau"], tuple(c[oc])) for c in cards]
        tie = [m for m, t in ts if t == tuple(FB[oc])]; beat = [m for m, t in ts if better(t, FB[oc])]
        key = ["R-TH", "R-TC", "R-TK0", "R-TK9"]
        kms_tie = [m for m in key if any(tuple(k["out"][oc]["tally"]) == tuple(FB[oc]) for k in KMSJ["cards"][f] if k["comb"] + "-" + k["tau"] == m)]
        lost = [m for m in kms_tie if m not in tie]
        w = "KEEP THEIR TIE" if not lost else "LOSE IT (" + ", ".join(lost) + ")"
        OUT["words"].setdefault(f, {})[oc] = dict(word=w, ties=tie, beats=beat, kms1_tie_members=kms_tie)
        P(f"  WORD [{f}] ({oc}): motion members {w}; ties {tie}; beats {beat}")
OUT["wall_s"] = time.time() - T0
tag = "_MUTATE" if MUTK else ""
json.dump(OUT, open(os.path.join(HERE, f"ksd1_card{tag}.json"), "w"), indent=1,
          default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else (bool(o) if isinstance(o, np.bool_) else str(o)))
open(os.path.join(HERE, f"ksd1_card{tag}.out"), "w").write("\n".join(M.LOG) + "\n")
print(f"wall {OUT['wall_s']:.0f} s")
