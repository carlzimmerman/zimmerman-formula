"""RHC1 final assembly after Carl's Gault+2021 download (FETCH_LOG.md, DEPARTURES D4).
Frozen FM v1 (rhc1_huds.json, rhc1_k1g.json, rhc1_k0.json, rhc1_k2.json) is the pre-registered method; FM v4 (D4:
rhc1_huds_v4.json, rhc1_k0_v4.json, rhc1_k2_v4.json) is reported beside it.  Both AGC 114905 cubes are reported (the
record's C+D in K0, Gault's in the HUD set); the HUD median uses the Gault set as listed in targets.csv (decided in D4:
every Gault cube, no pick).  MUTATE (a0 x 10) recomputed from the stored g_N, g_obs.  Writes rhc1_final2.json / .out,
rhc1_table.csv, RHC1.lean (+ compile output).  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, csv, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.argv = [sys.argv[0]]
import rhc1_run as RR, fm
J = lambda f: json.load(open(os.path.join(HERE, f)))
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
H1 = J("rhc1_huds.json")["HUDS"]; H4 = J("rhc1_huds_v4.json")["HUDS"]
K0 = J("rhc1_k0.json")["K0"]; K0v4 = J("rhc1_k0_v4.json")["K0"]; K1a = J("rhc1_k1.json")["K1"]; K1g = J("rhc1_k1g.json")["K1"]
K2 = J("rhc1_k2.json")["K2"]; K2v4 = J("rhc1_k2_v4.json")["K2"]
FT = ("canonical", "alt")

def summary(rows, tag):
    good = [r for r in rows if not r["quality"]]
    res = {}
    for f in FT:
        d = np.array([r["Delta"][f] for r in good]); pr = [r["Delta"][f] - r["rec"][f] for r in good if r["rec"]]
        res[f] = dict(n=len(good), median=float(np.median(d)), mean=float(np.mean(d)), n_paired=len(pr),
                      shift=float(np.median(pr)) if pr else None, rec_median=float(np.median([r["rec"][f] for r in good if r["rec"]])) if pr else None)
        P(f"{tag} {f}: n {len(good)} median {res[f]['median']:+.3f} mean {res[f]['mean']:+.3f}; paired with RAW10 (n {len(pr)}): "
          f"FM {np.median([r['Delta'][f] for r in good if r['rec']]):+.3f} vs single-dish {res[f]['rec_median']:+.3f}, shift {res[f]['shift']:+.3f}")
    return res, good

P("== frozen FM v1 on the Gault+2021 cubes ==")
for r in H1:
    P(f"  {r['name']:11s} i {r['inc']:5.1f} +- {r['e_inc']:4.1f}  R_last {r['R_last']:5.1f} kpc  Delta {r['Delta']['canonical']:+.3f} / {r['Delta']['alt']:+.3f}"
      f"  Newton {r['DeltaN']:+.3f}  i_10 {r['an']['i10']['canonical']:5.1f}  RAW10 " + (f"{r['rec']['canonical']:+.3f}" if r["rec"] else "  none") +
      f"  {'ok' if not r['quality'] else 'QUALITY FAIL: ' + '; '.join(r['quality'])}")
S1, G1 = summary(H1, "v1 HUDs")
P(f"AGC 114905 two cubes (v1): Gault {[r for r in H1 if r['name'] == 'AGC 114905'][0]['Delta']['canonical']:+.3f}; record C+D {K0['an']['Delta']['canonical']:+.3f}")
alt_set = [r for r in G1 if r["name"] != "AGC 114905"] + [RR.k0_as_hud(K0)]
P(f"v1 median with the C+D cube in place of Gault's for AGC 114905: {np.median([r['Delta']['canonical'] for r in alt_set]):+.3f} / "
  f"{np.median([r['Delta']['alt'] for r in alt_set]):+.3f}")
P("== FM v4 (D4) on the same cubes, information ==")
for r in H4:
    bad = []
    if r["inc"] <= 10.01: bad.append("i at 10 deg bound")
    vc = np.array(r["an"]["Vc"])
    if (vc < 1.0).any() or (vc > 300).any(): bad.append("V node at 0 or > 300 km/s")
    r["v4_flags"] = bad
    P(f"  {r['name']:11s} i {r['inc']:5.1f}  Delta {r['Delta']['canonical']:+.3f}  flags {bad or 'none'}")
nbad = sum(bool(r["v4_flags"]) for r in H4)
P(f"v4: {nbad} of {len(H4)} fits hit the tilt bound or a velocity node at 0 / > 300 km/s; v4 HUD numbers not usable")

# controls
k1ok = [m for m in K1g["mocks"] if not m["quality"] and np.isfinite(m["Delta"])]
k1info = dict(n_pass=len(k1ok), mean_pass=float(np.mean([m["Delta"] for m in k1ok])), se_pass=float(np.std([m["Delta"] for m in k1ok], ddof=1) / math.sqrt(len(k1ok))))
P(f"K0 v1 {'PASS' if K0['pass_'] else 'FAIL'} ({K0['delta_rawcube_row']:+.3f}); K0 v4 {'PASS' if K0v4['pass_'] else 'FAIL'} ({K0v4['delta_rawcube_row']:+.3f})")
P(f"K1 v1 AGC 114905 template (first run): {K1a['mean']:+.3f} +- {K1a['se']:.3f} PASS; K1 v1 Gault templates (frozen set-up): FAIL "
  f"(NaN mocks in the frozen mean; {30 - len(k1ok)} of 30 fail quality); quality-passing mocks {k1info['mean_pass']:+.3f} +- {k1info['se_pass']:.3f} (n {len(k1ok)})")
P(f"K2 v1 FAIL (median {K2['median_abs']:.3f}); K2 v4 FAIL (median {K2v4['median_abs']:.3f}, DDO 87 "
  f"{[x for x in K2v4['rows'] if x['name'] == 'UGC05918'][0]['med_abs']:.3f} > 0.10)")

# MUTATE a0 x 10 on the v1 rows (from stored g_N and g_obs)
mut = {}
for f in FT:
    a0 = fm.A0[f] * 10; d = []
    for r in G1:
        sel = np.array(r["an"]["sel"], bool); gN = np.array(r["an"]["gN"])[sel]; go = np.array(r["an"]["go"])[sel]
        d.append(float(np.mean(np.log10(go / (gN * fm.nu_B(gN / a0))))))
    mut[f] = float(np.median(d)) - S1[f]["median"]
P(f"MUTATE a0 x 10 (v1 HUDs): median moves {mut['canonical']:+.3f} / {mut['alt']:+.3f} -> {'VOID' if min(abs(v) for v in mut.values()) <= 0.10 else 'not void'}")

# LCDM like for like (v1 rows)
P("== LCDM like for like (LCU1 as LAW2, v1 rows) ==")
LCDM = RR.lcdm(G1)
for k, v in LCDM.items(): P(f"  LCDM {k}: median {v['median']:+.3f} {v['word']} (n {v['n']})")
# correlates
P("== correlates (v1 HUDs passing quality; n < 8 would be descriptive) ==")
RR.OUT.clear(); CORR = {f: RR.correlates(G1, f) for f in FT}
for s in RR.OUT: P("  " + s)
# words
WORDS = {}
for f in FT:
    M = S1[f]["median"]; sh = S1[f]["shift"]; n = S1[f]["n"]; npair = S1[f]["n_paired"]
    if_ctrl = "DISSOLVES" if M >= -0.10 else ("SHRINKS" if (npair >= 3 and sh >= 0.15) else "STANDS")
    WORDS[f] = dict(word="NOT EVALUABLE", why="controls fail (K2 v1 and v4; K1 with the Gault templates)", n_C=n, median=M, shift=sh,
                    word_if_controls_passed=if_ctrl)
    P(f"WORD {f}: NOT EVALUABLE (controls fail); n_C {n}, median {M:+.3f}, paired shift {sh:+.3f}; the lines would read {if_ctrl}")

# table
with open(os.path.join(HERE, "rhc1_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["name", "source", "D_Mpc", "Mstar", "Rd_kpc", "Mgas_fm", "i_v1", "e_i_v1", "sigma_v1", "R_last_kpc",
                                    "Delta_can_v1", "Delta_alt_v1", "DeltaN_v1", "i10_can_v1", "Delta_can_RAW10", "quality_v1", "i_v4", "Delta_can_v4", "v4_flags"])
    v4 = {r["name"]: r for r in H4}
    for r in H1:
        x = v4[r["name"]]
        w.writerow([r["name"], r["src"], f"{r['D']:.1f}", f"{r['baryons']['Mst']:.3e}", f"{r['baryons']['Rd']:.2f}", f"{r['Mgas_fm']:.3e}",
                    f"{r['inc']:.1f}", f"{r['e_inc']:.1f}", f"{r['sigma']:.1f}", f"{r['R_last']:.1f}", f"{r['Delta']['canonical']:+.4f}",
                    f"{r['Delta']['alt']:+.4f}", f"{r['DeltaN']:+.4f}", f"{r['an']['i10']['canonical']:.1f}",
                    f"{r['rec']['canonical']:+.4f}" if r["rec"] else "", "; ".join(r["quality"]) or "ok", f"{x['inc']:.1f}",
                    f"{x['Delta']['canonical']:+.4f}", "; ".join(x["v4_flags"]) or "none"])
json.dump(RR.jsonable(dict(v1=S1, MUTATE=mut, LCDM=LCDM, CORR=CORR, WORDS=WORDS, K1g_info=k1info, v4_bad=nbad)),
          open(os.path.join(HERE, "rhc1_final2.json"), "w"), indent=1)

# Lean
I = lambda x: int(round(1000 * x))
L = ["-- RHC1 tally after Carl's Gault+2021 download (x 1000 dex, decidable). Generated by rhc1_final2.py.",
     "inductive Word | dissolves | shrinks | stands | notEvaluable deriving DecidableEq, Repr",
     "def word (nC : Nat) (ctrl : Bool) (m shift : Int) (npair : Nat) : Word :=",
     "  if nC < 5 || !ctrl then Word.notEvaluable else if m >= -100 then Word.dissolves",
     "  else if (npair >= 3 && shift >= 150) || (npair < 3 && m >= -350) then Word.shrinks else Word.stands",
     f"theorem K2_v1_fails : ({I(K2['median_abs'])} <= 50) = false := by decide",
     f"theorem K2_v4_DDO87_over_line : ({I([x for x in K2v4['rows'] if x['name'] == 'UGC05918'][0]['med_abs'])} <= 100) = false := by decide",
     f"theorem MUTATE_moves : ({abs(I(mut['canonical']))} > 100 && {abs(I(mut['alt']))} > 100) = true := by decide"]
for f in FT:
    s = S1[f]
    L.append(f"theorem word_{f} : word {s['n']} false ({I(s['median'])}) ({I(s['shift'])}) {s['n_paired']} = Word.notEvaluable := by decide")
    L.append(f"theorem lines_if_controls_passed_{f} : word {s['n']} true ({I(s['median'])}) ({I(s['shift'])}) {s['n_paired']} = Word.stands := by decide")
    L.append(f"theorem below_line_{f} : ({I(s['median'])} < -100) = true := by decide")
open(os.path.join(HERE, "RHC1.lean"), "w").write("\n".join(L) + "\n")
p = subprocess.run(["lean", os.path.join(HERE, "RHC1.lean")], capture_output=True, text=True)
open(os.path.join(HERE, "RHC1_lean.out"), "w").write(f"exit {p.returncode}\n{p.stdout}{p.stderr}")
P(f"lean exit {p.returncode} {(p.stdout + p.stderr)[:300]}")
open(os.path.join(HERE, "rhc1_final2.out"), "w").write("\n".join(OUT) + "\n")
