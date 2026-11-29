#!/usr/bin/env python3
"""EFD1 lane words (FROZEN_CRITERIA.md sections 3, 4, 6; AMENDMENTS.md A1): combines efd1_gradeA.json, efd1b_grade.json,
efd1b_valid.json and smoke/smoke_check.json; the forest-allowed boost A_allow = A_B sqrt(4 / (D + 2 SE)) with the sigma
ratios it gives (CLASS spectrum, same k_b; efd1_design.py's integral).
  python3 -s -E -B efd1_words.py -> efd1_words.json / .out
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def J(f):
    p = os.path.join(HERE, f); return json.load(open(p)) if os.path.exists(p) else None
GA, GB, VA, SM, DES = J("efd1_gradeA.json"), J("efd1b_grade.json"), J("efd1b_valid.json"), J("smoke/smoke_check.json"), J("efd1_design.json")
FOOTS = ("canonical", "alt"); ORDER = ("A1", "A2", "A3"); KB = DES["k_b"]
# sigma ratios for A_allow (design's integral, copied)
S = J("cla4_setup.json"); C = S["cosmo"]; rho_m0 = C["Om"] * C["rhoc0"]; FB, XS = S["FB_ref"], S["XS"]
kP = np.array(S["pk"]["k_per_Mpc"]); PP = np.array(S["pk"]["P_Mpc3"])
sh = (math.log(PP[-1]) - math.log(PP[-20])) / (math.log(kP[-1]) - math.log(kP[-20]))
KI = np.geomspace(1e-4, 1e4, 200000); lk = np.log(KI); PI = np.exp(np.interp(lk, np.log(kP), np.log(PP))); hi = lk > math.log(kP[-1])
PI[hi] = np.exp(math.log(PP[-1]) + sh * (lk[hi] - math.log(kP[-1])))
def W(x): x = np.maximum(x, 1e-6); return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
def sig(R, A):
    B = 1 + A * (KI / KB) ** 4 / (1 + (KI / KB) ** 4)
    return math.sqrt(np.trapz(PI * B * W(KI * R) ** 2 * KI ** 2, KI) / (2 * math.pi ** 2))
def RL(T): return (3 * XS / (1 - FB) * 10 ** T / (4 * math.pi * rho_m0)) ** (1 / 3) / 1000.0
def ratios(A): return {T: sig(RL(T), A) / sig(RL(T), 0.0) for T in (9.0, 9.4, 10.45)}

RES = dict(lane="EFD1", criteria_sha256=open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0], note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.", footings={})
kaA = all(v["pass_"] for v in GA["known_answers"].values()); kaB0 = bool(SM and SM.get("KA_B0_pass"))
P(f"known answers part A: {'PASS' if kaA else 'FAIL'} ({', '.join(k for k, v in GA['known_answers'].items() if not v['pass_']) or 'all pass'}); KA-B0 smoke: {'PASS' if kaB0 else 'FAIL / missing'}")
def anyd(nm): return any(GA["amps"][nm]["footings"][f]["delivers"] for f in FOOTS)
FROZEN = ["A3"] + (["A2"] if anyd("A3") else []) + (["A1"] if anyd("A3") and "A2" in GA["amps"] and anyd("A2") else [])
ALLRUN = [nm for nm in ORDER if nm in GA["amps"]]
P(f"amplitudes by the frozen stop rule: {FROZEN}; all run (A2 POST HOC, AMENDMENTS.md A2): {ALLRUN}")
for reading, amps_run in (("FROZEN", [nm for nm in ORDER if nm in FROZEN]), ("POST HOC (all run amplitudes)", ALLRUN)):
  P(f"\n##### {reading}")
  for ft in FOOTS:
      A = {nm: GA["amps"][nm]["footings"][ft] for nm in amps_run}
      dl = [nm for nm in amps_run if A[nm]["delivers"]]
      complete = all(A[nm]["complete"] for nm in amps_run) and "A3" in amps_run
      border = [nm for nm in amps_run if A[nm]["dwarf_word"] == "DWARFS BORDERLINE"]
      # section 3: the chosen B amplitude (both footings / either / else A3)
      both = [nm for nm in amps_run if all(GA["amps"][nm]["footings"][f]["delivers"] for f in FOOTS)]
      either = [nm for nm in amps_run if any(GA["amps"][nm]["footings"][f]["delivers"] for f in FOOTS)]
      chosen = both[0] if both else either[0] if either else "A3"
      Bft = GB["footings"][ft] if GB else None; Bamp = GB.get("amp") if GB else None
      fw_run = Bft["lane_words"]["forest_word"] if Bft else "FOREST NOT RESOLVED (part B not run)"
      if Bamp == chosen: fw = fw_run
      elif VA and not VA["amps"][chosen]["valid"]:
          fw = (f"FOREST BROKEN (measured at {Bamp}; {chosen} lies beyond the build)" if fw_run.startswith("FOREST BROKEN")
                else f"FOREST NOT RESOLVED ({chosen} not evaluable in this build; {Bamp}: {fw_run})")
      else: fw = f"FOREST NOT RESOLVED (B ran at {Bamp}, not the chosen {chosen})"
      mu = GA["MUTATE"][ft]; mub = []
      if mu["MU_A0"].get("applicable"): mub.append(("MU-A0", mu["MU_A0"]["bites"]))
      if mu.get("MU_A1", {}).get("applicable"): mub.append(("MU-A1", mu["MU_A1"]["bites"]))
      mB = Bft["twins"]["MU"].get("all_bite") if Bft else None
      if mB is not None: mub.append(("MU-B", mB))
      twok = bool(Bft and Bft["twins"]["TWA"]["bites"] and Bft["twins"]["TWB"]["bites"])
      kaBf = [k_ for k_, v_ in (Bft["known_answers"].items() if Bft else []) if isinstance(v_, dict) and not v_.get("pass_", all(v_.get("pass_by_case", {}).values()))]
      if not kaA or not kaB0 or kaBf or any(b is False for _, b in mub): w = "NO VERDICT"
      elif dl:
          w = "EARLIER FORMATION WORKS" if fw == "FOREST HOLDS" else "DWARFS DELIVERED BUT FOREST BROKEN" if fw.startswith("FOREST BROKEN") else "NOT RESOLVED"
      elif not complete or border: w = "NOT RESOLVED"
      else: w = "FOREST HOLDS BUT DWARFS SHORT" if fw == "FOREST HOLDS" else "BOTH FAIL" if fw.startswith("FOREST BROKEN") else "NOT RESOLVED"
      mg = mu["MU_G"]; note = "" if mg.get("bites") is not False else " (giants twin does not bite)"
      allow = {}
      if Bft and Bamp in DES["A"]:
          AB = DES["A"][Bamp]
          for nm in ("RB", "HB2", "HB3"):
              c = Bft["cases"].get(nm)
              if c:
                  Aa = AB * math.sqrt(4.0 / (c["D"] + 2 * c["SE"])); allow[nm] = dict(D=c["D"], SE=c["SE"], A_allow=Aa, sigma_ratio=ratios(Aa))
      behind = ("BOTH FAIL" if (not dl and fw.startswith("FOREST BROKEN")) else "DWARFS DELIVERED BUT FOREST BROKEN" if (dl and fw.startswith("FOREST BROKEN")) else "see words")
      RES.setdefault("readings", {}).setdefault(reading, {})[ft] = dict(lane_word=w + note, known_answer_failures_B=kaBf, word_behind_no_verdict=behind, delivering_amps=dl, chosen_B_amp=chosen, B_amp_run=Bamp, forest_word=fw, forest_word_at_run=fw_run,
                                 mutate=mub, twins_TWA_TWB_bite=twok, MU_G=mg.get("word"), forest_allowed=allow,
                                 A_words={nm: (A[nm]["dwarf_word"], A[nm]["giants_word"]) for nm in amps_run})
      P(f"\n[{ft}] LANE WORD: {w + note}" + (f" (failing known answers, part B: {kaBf}; behind it: {behind})" if w == "NO VERDICT" else ""))
      P(f"[{ft}] part A: " + "; ".join(f"{nm}: {A[nm]['dwarf_word']} / {A[nm]['giants_word']}" for nm in amps_run) + f"; delivering: {dl or 'none'}")
      P(f"[{ft}] forest: chosen amplitude {chosen}, B run at {Bamp}: {fw_run}; word at the chosen amplitude: {fw}")
      P(f"[{ft}] MUTATE: {mub}; TW-A / TW-B bite: {twok}; giants twin MU-G: {mg.get('word')} (bites {mg.get('bites')})")
      for nm, v in allow.items():
          r = v["sigma_ratio"]
          P(f"[{ft}] forest-allowed boost from {nm} at {Bamp}: D {v['D']:.4g} (SE {v['SE']:.3g}) -> A_allow {v['A_allow']:.4g}; sigma ratio there 9.0 {r[9.0]:.4f}, 9.4 {r[9.4]:.4f}, 10.45 {r[10.45]:.4f}")
json.dump(RES, open(os.path.join(HERE, "efd1_words.json"), "w"), indent=1, default=str)
P("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
open(os.path.join(HERE, "efd1_words.out"), "w").write("\n".join(OUT) + "\n")
