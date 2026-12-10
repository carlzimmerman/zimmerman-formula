"""FMX1 grade (FROZEN_CRITERIA.md sections 5-6, FREEZE.md): reads the frozen v5b outputs, writes fmx1_grade.json / .out
and fmx1_table.csv.  Words per footing; paired shift vs RAW10; shift vs RHC1 v1; law-mock null; LCDM like for like (LCU1
run_lcdm read-only via RHC1's lcdm); MUTATE (b).  Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, csv, math, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault("FM5", "v5b")
import fmx1_run as X
RR = X.RR; OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
rows = [json.loads(l) for l in open(os.path.join(HERE, "fmx1_huds_v5b.jsonl"))]
K1 = json.load(open(os.path.join(HERE, "fmx1_k1_v5b.json"))); K2 = json.load(open(os.path.join(HERE, "fmx1_k2_v5b.json")))
rhc = {r["name"]: r for r in json.load(open(os.path.join(X.RHC1, "rhc1_huds.json")))["HUDS"]}
gault = [r for r in rows if r["name"] != "AGC 114905 C+D"]; good = [r for r in gault if not r["quality"]]
law = np.array([m["Delta_rec"] for m in K1["mocks"] if m["key"].startswith("L") and not m["quality"]]); B = float(law.mean())
ctrl = bool(K2["pass_"] and K1["K1L"]["pass_"] and K1["K1V"]["pass_"])
rng = np.random.default_rng(20261210); n = len(good)
null = np.median(law[rng.integers(0, law.size, (10000, n))], axis=1)
res = dict(B=B, controls=dict(K2=K2["pass_"], K1L=K1["K1L"]["pass_"], K1V=K1["K1V"]["pass_"]), words={})
for f, k10 in (("canonical", "Delta_can"), ("alt", "Delta_alt")):
    d = np.array([r["Delta"][f]["med"] for r in good]); M = float(np.median(d))
    # law-mock null: mocks planted canonical; alt read of the same mocks for the alt footing
    lawf = law if f == "canonical" else np.array([m["Delta_rec_alt"] for m in K1["mocks"] if m["key"].startswith("L") and not m["quality"]])
    Bf = float(lawf.mean()); nullf = np.median(lawf[np.random.default_rng(20261210).integers(0, lawf.size, (10000, n))], axis=1)
    p = float(np.mean(nullf <= M))
    pr = [r["Delta"][f]["med"] - float(RR.R10[r["name"]][k10]) for r in good if r["name"] in RR.R10]
    pv1 = [r["Delta"][f]["med"] - rhc[r["name"]]["Delta"][f] for r in good if r["name"] in rhc and not rhc[r["name"]]["quality"]]
    mut = float(np.median([r["Delta_MUT"][f] for r in good])); moved = abs(mut - M) > 0.10
    if   n >= 5 and p < 0.01 and M - Bf < -0.10: line = "STANDS"
    elif n >= 5 and p >= 0.05: line = "ARTEFACT"
    elif n >= 5: line = "UNDECIDED"
    else: line = "NOT EVALUABLE (n < 5)"
    word = line if (ctrl and moved and n >= 5) else "NOT EVALUABLE"
    # bootstrap over galaxies of the median (information)
    bs = np.median(d[np.random.default_rng(7).integers(0, n, (10000, n))], axis=1)
    res["words"][f] = dict(n=n, M=M, M_ci68=[float(np.percentile(bs, 16)), float(np.percentile(bs, 84))], B=Bf, M_minus_B=M - Bf, p=p,
                           paired_shift_raw10=float(np.median(pr)), n_paired=len(pr), shift_vs_rhc1_v1=float(np.median(pv1)), n_v1=len(pv1),
                           median_MUT=mut, mutate_moves=moved, line_reading=line, word=word, mean=float(d.mean()))
    w = res["words"][f]
    P(f"{f}: n {n}, median Delta {M:+.3f} (68% bootstrap {w['M_ci68'][0]:+.3f} to {w['M_ci68'][1]:+.3f}); law-mock bias B {Bf:+.3f}; M - B {M - Bf:+.3f}; "
      f"null p {p:.4f}; paired shift vs RAW10 {w['paired_shift_raw10']:+.3f} (n {len(pr)}); vs RHC1 v1 {w['shift_vs_rhc1_v1']:+.3f} (n {len(pv1)}); "
      f"MUTATE a0x10 median {mut:+.3f} ({'moves' if moved else 'VOID'}); lines read {line}; controls {'pass' if ctrl else 'FAIL (K2)'} -> WORD {word}")
# LCDM like for like: RHC1's lcdm() on FMX1 rows (outer V nodes at the posterior mode's gN / g_obs; FMX1 baryons)
lc_rows = []
for r in good:
    an = dict(sel=r["sel"], R=r["vnodes_kpc"], gN=r["gN_mode"], go=r["go_mode"])
    lc_rows.append(dict(name=r["name"], an=an, baryons=r["baryons"], Mgas_fm=r["Mgas_mode"]))
with contextlib.redirect_stdout(io.StringIO()): res["LCDM"] = RR.lcdm(lc_rows)
for k, v in res["LCDM"].items(): P(f"LCDM {k}: median {v['median']:+.3f} {v['word']} (n {v['n']})")
# table
with open(os.path.join(HERE, "fmx1_table.csv"), "w") as fh:
    wr = csv.writer(fh); wr.writerow(["name", "D_Mpc", "i_med", "i_lo", "i_hi", "R_last_kpc", "beams", "Vc_outer", "Delta_can", "Delta_can_lo", "Delta_can_hi",
                                      "Delta_alt", "DeltaN", "RAW10_can", "RHC1_v1_can", "quality"])
    for r in rows:
        wr.writerow([r["name"], f"{r['D']:.1f}", f"{r['i_med']:.1f}", f"{r['i_lo']:.1f}", f"{r['i_hi']:.1f}", f"{r['R_last']:.1f}", f"{r['R_last'] / r['beam_kpc']:.1f}",
                     f"{r['Vc_med'][-1]:.1f}", f"{r['Delta']['canonical']['med']:+.3f}", f"{r['Delta']['canonical']['lo']:+.3f}", f"{r['Delta']['canonical']['hi']:+.3f}",
                     f"{r['Delta']['alt']['med']:+.3f}", f"{r['DeltaN']:+.3f}", RR.R10[r["name"]]["Delta_can"] if r["name"] in RR.R10 else "",
                     f"{rhc[r['name']]['Delta']['canonical']:+.3f}" if r["name"] in rhc and not rhc[r["name"]]["quality"] else "", ";".join(r["quality"]) or "ok"])
json.dump(X.J(res), open(os.path.join(HERE, "fmx1_grade.json"), "w"), indent=1)
open(os.path.join(HERE, "fmx1_grade.out"), "w").write("\n".join(OUT) + "\n")
