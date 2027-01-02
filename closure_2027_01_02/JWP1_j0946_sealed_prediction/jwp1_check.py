"""JWP1: is every number of the note in the sealed files it comes from? argv: nothing | mutate (one number changed; must fail).
Run from the repository or from the unpacked archive. No network. Information only; adopts nothing."""
import hashlib, json, math, re, sys; from pathlib import Path
H = Path(__file__).resolve().parent; R = next(p for p in H.parents if (p / "campaign_fresh_gravity" / "CFG667_j0946_jwst_prereg").exists())
S = R / "campaign_fresh_gravity" / "CFG667_j0946_jwst_prereg"; T = (H / "j0946_prediction_2027.tex").read_text()
if "mutate" in sys.argv: T = T.replace("1.076 / 1.092", "1.067 / 1.092")
raw = (S / "cfg667_predictions.json").read_bytes(); J = json.loads(raw); P = J["points"]; bad = 0
def ok(c, what):
    global bad; bad += not c; print("ok  " if c else "FAIL", what)
h = hashlib.sha256(raw).hexdigest()
ok(h == "7c3029fa5dc3d7f9302b3e464679e780bb7488089611a7a95e1060529fc769fd" and h in T and h in (S / "cfg667_PREDICTIONS_HASH.txt").read_text(), "sealed hash is the file's, the note's and the stored one")
def pt(f, R0, m): return next(v for v in P[f].values() if abs(v["R_kpc"] - R0) < 1e-9 and abs(math.log10(v["M_lens"]) - m) < 0.01)
O = (S / "cfg667.out").read_text()
def line(foot, name):
    blk = O.split("== " + foot)[1].split("\n", 1)[1].split("\n==")[0]; return re.search(re.escape(name) + r".*Q_max ([\d.]+); SURVIVES Q_obs <= ([\d.]+); EXCLUDED Q_obs > ([\d.]+)", blk).groups()
for name, lab in (("Vegetti+2010 dark, M3D<0.3kpc", "0.3"), ("Vegetti+2010 dark, M3D<0.6kpc", "0.6"), ("2506.07978 luminous, Mproj<1kpc median", "1")):
    c, a = line("canonical", name), line("alt", name)
    row = f"{c[0]} / {a[0]} & {c[1]} / {a[1]} & {c[2]} / {a[2]}"
    ok(row in T, f"table row at {lab} kpc, as in the sealed output: {row}")
c, a = pt("canonical", 0.3, math.log10(5.8e8)), pt("alt", 0.3, math.log10(5.8e8))
ok(f"{c['M_b_min']/1e8:.2f}\\times10^8$ / ${a['M_b_min']/1e8:.2f}\\times10^8" in T, "normal mass needed inside 0.3 kpc")
ok(f"{round(100/c['Q_max'])} / {round(100/a['Q_max'])} per cent" in T and min(1/c["Q_max"], 1/a["Q_max"]) > 0.9, "share of normal matter 1/Q_max, above 0.9")
ok(f"{round(100*(c['Q_max']-1))} or {round(100*(a['Q_max']-1))} per cent" in T, "what the law adds at the centre")
ok(f"{round(c['Q_max'],2):.2f} (or {round(a['Q_max'],2):.2f}" in T, "abstract's cap inside 0.3 kpc")
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
y = [G * p["M_b_min"] * MS / (0.3 * KPC) ** 2 / J["a0"][f] for f, p in (("canonical", c), ("alt", a))]
ok(f"{y[0]:.1f} / {y[1]:.1f} times $a_0$" in T and f"pull is {round(y[1])} to {round(y[0])} times" in T, f"pull at the centre in a0: {y[0]:.2f} / {y[1]:.2f}")
c1, a1 = pt("canonical", 1.0, 8.9), pt("alt", 1.0, 8.9)
ok(f"{c1['Q_max']:.1f} / {a1['Q_max']:.1f} inside 1" in T, "cap inside 1 kpc")
ok(f"{J['a0']['canonical']/1e-11:.2f}\\times10^{{-11}}" in T and f"{J['a0']['alt']/1e-10:.3f}\\times10^{{-10}}" in T, "the two values of a0")
ok(J["criteria"] == "44bf95584" and "44bf95584" in T and "52f4363bf" in T, "criteria and result commits")
ok(J["statement"].startswith("M_lens/nu_mono <= M_b(<R) <= M_lens") and "1.25 Q_max" in J["statement"] and "3 Q_max" in J["statement"] and "1.25\\,Q_{\\max}" in T and "3\\,Q_{\\max}" in T, "scoring lines are the sealed ones")
F = (S / "FROZEN_CRITERIA.md").read_text()
ok("≤ 20% of M_b" in F and "TENSION" in F and "NOT DIAGNOSTIC" in F and "M_lens/M_*,lim > 3 Q_max" in F and "20 per cent" in T, "rules as frozen: gas, tension, not diagnostic, limit")
L, M = (H / "compile.txt").read_text(), (H / "compile_MUTATE.txt").read_text()
ok(L.rstrip().endswith("exit 0") and "error" not in L and "sorry" not in L, "Lean certificate compiles clean")
ok(M.rstrip().endswith("exit 1") and M.count("error:") >= 5, "Lean twin fails")
for n in ("jwp1_bracket", "jwp1_Q_is_nu", "jwp1_share", "jwp1_share_090", "jwp1_external_lowers"):
    ok(("\\texttt{" + n.replace("_", "\\_") + "}") in T and f"theorem {n} " in (H / "JWP1.lean").read_text(), f"theorem {n} named in the note and present")
print("all checks pass" if not bad else "%d checks fail" % bad); sys.exit(bool(bad))
