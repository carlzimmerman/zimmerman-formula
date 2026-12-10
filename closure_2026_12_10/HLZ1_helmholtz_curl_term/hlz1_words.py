#!/usr/bin/env python3
"""HLZ1 words (FROZEN_CRITERIA.md section 4) from the stage JSONs; writes hlz1_words.out / .json, HLZ1.lean and
HLZ1_MUTATE.lean (shifts in units of 1e-4 dex, rounded). Information only; adopts nothing; changes no gate word."""
import os, sys, json, math
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__))
J = lambda s: json.load(open(os.path.join(H, f"hlz1_{s}.json")))
L = []
def P(s=""): print(s, flush=True); L.append(str(s))
FOOT = ("canonical", "alt")
NEED_HUD = {"canonical": -0.10 - (-0.507), "alt": -0.10 - (-0.545)}        # -median S_A needed: 0.407 / 0.445
NEED_AGC = {"canonical": -0.10 - (-0.837), "alt": -0.10 - (-0.876)}        # 0.737 / 0.776
EF_BAND = {"canonical": (70.84, 84.92), "alt": (75.00, 89.34)}             # RKZ2 exact-field band (AQUAL)
KZ_M, KZ_S = 66.4, 2.2
VAR = ("primary", "hz0.05", "hz0.3", "Rg0.667", "Rg1.5")


def word_shift(shifts, need):
    """shifts: list of S_A (dex) at primary and sweep ends; need: -S_A that would carry the gate across its line."""
    if all(abs(s) < 0.02 for s in shifts): return "NEGLIGIBLE"
    if any(-s >= need for s in shifts): return "MATERIAL"
    return "BOUNDED"


def dist(band):
    lo, hi = band
    if lo <= KZ_M <= hi: return 0.0
    return (lo - KZ_M) / KZ_S if KZ_M < lo else (KZ_M - hi) / KZ_S


out = {}; lean = []
I4 = lambda x: int(round(x * 1e4))
# ---------------------------------------------------------------- SPARC
sp = J("sparc")
P("== SPARC (G10a)")
for f in FOOT:
    k3 = sp["words"][f]; dT = sp["qx8_T"][f]
    drms = {"canonical": 0.0560 - 0.0541, "alt": 0.0558 - 0.0537}[f]       # QX8 law -> exact field, carried
    w = ("NOT EVALUABLE (QX8 NOT REPRODUCED)" if not k3["K3"].startswith("PASS") else word_shift([drms], 0.0660 - 0.0563 if f == "canonical" else 0.0660 - 0.0558))
    out[f"sparc|{f}"] = dict(word=w, drms=drms, K3=k3, T=dT)
    P(f"[{f}] K3 {k3['K3']} (median |dT| {k3['median_abs_dT']:.4f} dex over {k3['n']} points); QX8 per-point T median {dT['med']:+.4f} "
      f"(5-95 % {dT['p5']:+.4f} .. {dT['p95']:+.4f}); G10a rms change law -> exact field {drms:+.4f} (already in G10a) -> {w}")
    lean.append((f"sparc_{f}", [I4(drms)], I4(0.0660 - (0.0563 if f == "canonical" else 0.0558)) , w, "rms"))
# ---------------------------------------------------------------- HUDs, FRIDA
for tag, need in (("hud", NEED_HUD), ("frida", None)):
    d = J(tag)
    P(f"== {tag.upper()}")
    for f in FOOT:
        sh = [d[f"{f}|{v}"]["SA_med"] for v in VAR]
        P(f"[{f}] median S_A by variant " + ", ".join(f"{v} {s:+.4f}" for v, s in zip(VAR, sh)) +
          f"; S_Q primary {d[f'{f}|primary']['SQ_med']:+.4f}; S_A - S_Q primary {d[f'{f}|primary']['SAQ_med']:+.4f}; "
          f"W (info) primary {d[f'{f}|primary']['W_med']:+.4f}; n {d[f'{f}|primary']['n']}")
        if need:
            w = word_shift(sh, need[f]); out[f"{tag}|{f}"] = dict(word=w, shifts=sh, need=need[f])
            P(f"[{f}] need -S_A >= {need[f]:.3f} to reach the -0.10 line -> {w}")
            lean.append((f"{tag}_{f}", [I4(s) for s in sh], I4(need[f]), w, "dex"))
        else:
            out[f"{tag}|{f}"] = dict(shifts=sh, info=True)
# ---------------------------------------------------------------- AGC 114905
a = J("agc"); P("== AGC 114905 (R = 9.9 kpc)")
for f in FOOT:
    sh = [a[f"{f}|{v}"]["SA"][3] for v in VAR]
    w = word_shift(sh, NEED_AGC[f]); out[f"agc|{f}"] = dict(word=w, shifts=sh, need=NEED_AGC[f])
    P(f"[{f}] S_A at 9.9 kpc by variant " + ", ".join(f"{v} {s:+.4f}" for v, s in zip(VAR, sh)) + f"; need {NEED_AGC[f]:.3f} -> {w}")
    lean.append((f"agc_{f}", [I4(s) for s in sh], I4(NEED_AGC[f]), w, "dex"))
# ---------------------------------------------------------------- Milky Way
m = J("mw"); P("== Milky Way K_z(R0, 1.1 kpc) / 2piG (G16 exact-field column)")
for f in FOOT:
    rows = [v for k, v in m.items() if k.startswith(f + "|") and not k.endswith("mcmillan_info")]
    KA = [r["KA"] for r in rows]; KQ = [r["KQ"] for r in rows]; KL = [r["KL"] for r in rows]
    bA, bQ, bL = (min(KA), max(KA)), (min(KQ), max(KQ)), (min(KL), max(KL))
    dA, dQ = dist(bA), dist(bQ)
    edgeA, edgeQ = (bA[0] if KZ_M < bA[0] else bA[1]), (bQ[0] if KZ_M < bQ[0] else bQ[1])
    shift = math.log10(edgeQ / edgeA)
    cross = (dA >= 3) != (dQ >= 3)
    w = "NEGLIGIBLE" if abs(shift) < 0.02 else ("MATERIAL" if cross else "BOUNDED")
    rkz = dist(EF_BAND[f])
    out[f"mw|{f}"] = dict(word=w, bandA=bA, bandQ=bQ, bandL=bL, dA=dA, dQ=dQ, shift=shift, rkz_band=EF_BAND[f], rkz_d=rkz,
                          check=[(r["tag"], r["KA"]) for r in rows])
    P(f"[{f}] AQUAL band {bA[0]:.2f}-{bA[1]:.2f} (d {dA:.2f}; RKZ2/PSR1 {EF_BAND[f][0]:.2f}-{EF_BAND[f][1]:.2f}, d {rkz:.2f}); "
      f"QUMOND band {bQ[0]:.2f}-{bQ[1]:.2f} (d {dQ:.2f}); algebraic {bL[0]:.2f}-{bL[1]:.2f}; nearest-edge shift {shift:+.4f} dex -> {w}")
    lean.append((f"mw_{f}", [I4(shift)], 0, w, "mw", int(round(dA * 100)), int(round(dQ * 100))))
json.dump(out, open(os.path.join(H, "hlz1_words.json"), "w"), indent=1)
open(os.path.join(H, "hlz1_words.out"), "w").write("\n".join(L) + "\n")

# ---------------------------------------------------------------- Lean
HDR = ["-- HLZ1: words of FROZEN_CRITERIA.md section 4 from the run's numbers (shifts x 1e4 dex, rounded).",
       "-- NEGLIGIBLE if every |s| < 200; MATERIAL if some -s >= need; else BOUNDED. MW: by the 3-sigma crossing.",
       "inductive W | negligible | bounded | material deriving DecidableEq, Repr",
       "def absI (x : Int) : Int := if x < 0 then -x else x",
       "def word (ss : List Int) (need : Int) : W :=",
       "  if ss.all (fun s => absI s < 200) then W.negligible",
       "  else if ss.any (fun s => decide (-s >= need)) then W.material else W.bounded",
       "def wordRms (d : Int) (margin : Int) : W :=",
       "  if absI d < 200 then W.negligible else if d >= margin then W.material else W.bounded",
       "def wordMW (s dA dQ : Int) : W :=",
       "  if absI s < 200 then W.negligible else if decide (dA >= 300) != decide (dQ >= 300) then W.material else W.bounded",
       "-- crossing arithmetic: the HUD median Delta -0.507 (canonical) reaches the -0.10 line iff -S_A >= 0.407",
       "theorem hud_cross_can (s : Int) : (-5070 - s >= -1000) ↔ (-s >= 4070) := by omega",
       "theorem hud_cross_alt (s : Int) : (-5450 - s >= -1000) ↔ (-s >= 4450) := by omega",
       "theorem agc_cross_can (s : Int) : (-8370 - s >= -1000) ↔ (-s >= 7370) := by omega",
       "theorem agc_cross_alt (s : Int) : (-8760 - s >= -1000) ↔ (-s >= 7760) := by omega"]
WN = {"NEGLIGIBLE": "W.negligible", "BOUNDED": "W.bounded", "MATERIAL": "W.material"}
def thm(item, wrong=False):
    nm, ss, need, w, kind = item[:5]
    tgt = WN.get(w)
    if tgt is None: return None
    if wrong: tgt = "W.material" if tgt != "W.material" else "W.negligible"
    lst = "[" + ", ".join(f"({s})" for s in ss) + "]"
    if kind == "rms": return f"theorem {nm} : wordRms ({ss[0]}) ({need}) = {tgt} := by decide"
    if kind == "mw": return f"theorem {nm} : wordMW ({ss[0]}) ({item[5]}) ({item[6]}) = {tgt} := by decide"
    return f"theorem {nm} : word {lst} ({need}) = {tgt} := by decide"
open(os.path.join(H, "HLZ1.lean"), "w").write("\n".join(HDR + [t for t in (thm(i) for i in lean) if t]) + "\n")
open(os.path.join(H, "HLZ1_MUTATE.lean"), "w").write("\n".join(HDR + [t for t in (thm(i, True) for i in lean) if t]) + "\n")
P("wrote HLZ1.lean and HLZ1_MUTATE.lean")
