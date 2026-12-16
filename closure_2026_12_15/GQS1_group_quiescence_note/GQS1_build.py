#!/usr/bin/env python3
"""GQS1 build (criteria 1f9251e7e6). Reads every number from the committed results of QW18-QW29, writes
GQS1_facts.json, the note (TeX filled from the facts only; PDF with tectonic offline), the Lean certificate and its
every-theorem-negated twin, compiles both, and ends "BUILD: READY" or "BUILD: NOT-READY (<item>)".

  python3 -I -B closure_2026_12_15/GQS1_group_quiescence_note/GQS1_build.py

Information only; not a gate row. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing.
"""
import hashlib, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "GQS1_group_quiescence_2026.tex"; PDF = TEX.replace(".tex", ".pdf")
Q12 = "qwen_4_push/AGENTS_2026_12_12"; D14 = "deepseek_push/AGENTS_2026_12_14_CLOSURE"; D15 = "deepseek_push/AGENTS_2026_12_15_CLOSURE"
SOURCES = {
    "QW18": f"{Q12}/QW18_RESIDUAL_FEATURES/qw18_results.out", "QW19": f"{Q12}/QW19_COMBINED_RESIDUAL/qw19_results.out",
    "QW20": f"{Q12}/QW20_GAS_ML_DECIDER/qw20_results.out", "QW21": f"{Q12}/QW21_FINDER_CONFOUNDER/qw21_results.out",
    "QW23": f"{D14}/QW23_APERTURE_SCAN/qw23_results.json", "QW23o": f"{D14}/QW23_APERTURE_SCAN/qw23_results.out",
    "QW24": f"{D14}/QW24_CENTRAL_SPLIT/qw24_results.json", "QW25": f"{D14}/QW25_PHASE_SPACE/qw25_results.json",
    "QW26": f"{D14}/QW26_STRUCTURE_CONTROLS/qw26_results.json", "QW27": f"{D15}/QW27_LOCAL_DENSITY/qw27_results.json",
    "QW28": f"{D15}/QW28_VELOCITY_BIAS/qw28_results.json", "QW29": f"{D15}/QW29_FORM_HALVES/qw29_results.json",
}
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "GQS1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def committed(rel):
    r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    return r.returncode == 0 and r.stdout == open(os.path.join(ROOT, rel), "rb").read()
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~"); open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode

# ------------------------------------------------------------------ facts
for k, rel in SOURCES.items():
    if not committed(rel): finish(f"BUILD: NOT-READY (source {rel} not committed at HEAD as on disk)", 1)
txt = {k: open(os.path.join(ROOT, v)).read() for k, v in SOURCES.items() if v.endswith(".out")}
js = {k: json.load(open(os.path.join(ROOT, v))) for k, v in SOURCES.items() if v.endswith(".json")}
F = {}
def rx(key, pat, src, n=1, grp=1):
    m = re.findall(pat, txt[src])
    if len(m) < n: finish(f"BUILD: NOT-READY (fact {key} not found in {src})", 1)
    v = m[n - 1]; F[key] = float(v if isinstance(v, str) else v[grp - 1])
rx("qw18.meanr.c", r"mean r on B ([+-][\d.]+) dex", "QW18", 1); rx("qw18.meanr.a", r"mean r on B ([+-][\d.]+) dex", "QW18", 2)
F["qw19.z"] = float(re.search(r"z ([+-][\d.]+), R2_B", txt["QW19"]).group(1))
F["qw19.R2B"] = float(re.search(r"R2_B ([\d.]+)", txt["QW19"]).group(1))
m = re.search(r"with log M_HALO \+ square ([+-][\d.]+), SE ([\d.]+), z ([+-][\d.]+)", txt["QW21"])
F["qw21.halo.s"], F["qw21.halo.se"], F["qw21.halo.z"] = map(float, m.groups())
F["qw23.n_sample"] = float(re.search(r"(\d+) groups", open(os.path.join(ROOT, SOURCES["QW23o"])).read()).group(1))
m = re.findall(r"R_ap (\d+): kept after regime cut \d+; F4 coefficient ([+-][\d.]+) dex per SD, jackknife SE [\d.]+, z ([+-][\d.]+)", txt["QW23o"])
for ap, s, z in m: F[f"qw23.{ap}.s"], F[f"qw23.{ap}.z"] = float(s), float(z)
c = js["QW24"]["canonical"]; F.update({"qw24.sq.s": c["s_q"]["s"], "qw24.sq.z": c["s_q"]["z"], "qw24.cq.s": c["c_q"]["s"], "qw24.cq.z": c["c_q"]["z"],
                                       "qw24.n": c["s_q"]["n"], "qw21.F4.s": c["F4"]["s"], "qw21.F4.z": c["F4"]["z"]})
c = js["QW27"]["canonical"]; F.update({"qw27.E.s": c["E"]["s"], "qw27.E.se": c["E"]["se"], "qw27.E.z": c["E"]["z"], "qw27.E.n": c["E"]["n"],
                                       "qw27.F10.z": c["E"]["zs"]["F10"], "qw27.F11.z": c["E"]["zs"]["F11"]})
a = js["QW27"]["alt"]; F.update({"qw27.E.s.alt": a["E"]["s"], "qw27.E.z.alt": a["E"]["z"]})
g = js["QW28"]["GA"]; F.update({"qw28.D.mean": g["mean"], "qw28.D.z": g["z"], "qw28.n_both": g["n"]})
c = js["QW28"]["canonical"]["B"]; F.update({"qw28.B.s": c["s"], "qw28.B.z": c["z"], "qw28.B.dz": c["d_z"]})
for foot in ("canonical", "alt"):
    c = js["QW29"][foot]; t = "" if foot == "canonical" else ".alt"
    F.update({f"qw29.betaA{t}": c["beta_A"], f"qw29.seA{t}": c["se_A"], f"qw29.zA{t}": c["z_A"], f"qw29.betaB{t}": c["beta_B"],
              f"qw29.seB{t}": c["se_B"], f"qw29.zB{t}": c["z_B"], f"qw29.zdiff{t}": c["z_diff"], f"qw29.shold{t}": c["s_hold"],
              f"qw29.zhold{t}": c["z_hold"], f"qw29.R2B{t}": c["R2_A"], f"qw29.R2Brefit{t}": c["R2_B"], f"qw29.nA{t}": c["nA"], f"qw29.nB{t}": c["nB"]})
k1 = js["QW29"]["canonical"].get("K1", {}); F["qw29.K1.ge5"] = float(k1.get("z_ge5", k1.get("ge5", -1)))
for lane in ("QW23", "QW24", "QW25", "QW26", "QW27", "QW28", "QW29"):
    if js[lane]["word_canonical"] != js[lane]["word_alt"]: finish(f"BUILD: NOT-READY ({lane} words differ by footing; note assumes equal)", 1)
W = {l: js[l]["word_canonical"] for l in ("QW23", "QW24", "QW25", "QW26", "QW27", "QW28", "QW29")}
W["QW19"] = re.search(r"(COMBINED-[A-Z-]+)", txt["QW19"]).group(1)
W["QW20"] = re.search(r"word \(canonical\): ([A-Z-]+)", txt["QW20"]).group(1); W["QW21"] = re.search(r"word \(canonical\): ([A-Z-]+)", txt["QW21"]).group(1)
F["factor.A"] = 10 ** (4 * F["qw29.betaA"]); F["factor.B"] = 10 ** (4 * F["qw29.betaB"]); F["factor.E"] = 10 ** (4 * F["qw27.E.s"])
F["meanr.factor.c"] = 10 ** (4 * F["qw18.meanr.c"])
json.dump(dict(facts=F, words=W, sources=SOURCES), open(os.path.join(HERE, "GQS1_facts.json"), "w"), indent=1, sort_keys=True)
P(f"facts: {len(F)} numbers and {len(W)} words from {len(SOURCES)} committed result files")
if F["qw29.K1.ge5"] < 0: P("note: QW29 K1 count not in JSON; certificate omits it")

# ------------------------------------------------------------------ note
f = lambda k, d=4, sign=True: (f"{F[k]:+.{d}f}" if sign else f"{F[k]:.{d}f}")
z = lambda k: f"{F[k]:+.2f}"
TEMPL = open(os.path.join(HERE, "GQS1_template.tex")).read()
fill = {"MEANRC": f("qw18.meanr.c"), "MEANRA": f("qw18.meanr.a"), "MEANRFAC": f"{F['meanr.factor.c']:.1f}",
        "Q19Z": z("qw19.z"), "Q19R2": f("qw19.R2B", 4, False),
        "F4S": f("qw21.F4.s"), "F4Z": z("qw21.F4.z"), "HALOS": f("qw21.halo.s"), "HALOZ": z("qw21.halo.z"),
        "AP250S": f("qw23.250.s"), "AP250Z": z("qw23.250.z"), "AP1000S": f("qw23.1000.s"), "AP1000Z": z("qw23.1000.z"),
        "SQS": f("qw24.sq.s"), "SQZ": z("qw24.sq.z"), "CQS": f("qw24.cq.s"), "CQZ": z("qw24.cq.z"), "N": f"{int(F['qw24.n']):,}",
        "NTOT": f"{int(F['qw23.n_sample']):,}",
        "ES": f("qw27.E.s"), "ESE": f("qw27.E.se", 4, False), "EZ": z("qw27.E.z"), "F10Z": z("qw27.F10.z"), "F11Z": z("qw27.F11.z"),
        "EFAC": f"{F['factor.E']:.2f}",
        "DMEAN": f("qw28.D.mean"), "DZ": z("qw28.D.z"), "NBOTH": f"{int(F['qw28.n_both']):,}", "BS": f("qw28.B.s"), "BZ": z("qw28.B.z"), "BDZ": z("qw28.B.dz"),
        "NA": f"{int(F['qw29.nA']):,}", "NB": f"{int(F['qw29.nB']):,}", "BA": f("qw29.betaA"), "SEA": f("qw29.seA", 4, False), "ZA": z("qw29.zA"),
        "BB": f("qw29.betaB"), "SEB": f("qw29.seB", 4, False), "ZB": z("qw29.zB"), "ZDIFF": z("qw29.zdiff"),
        "SHOLD": f("qw29.shold"), "ZHOLD": z("qw29.zhold"), "R2B": f("qw29.R2B", 4, False), "R2BR": f("qw29.R2Brefit", 4, False),
        "FACA": f"{F['factor.A']:.2f}", "FACB": f"{F['factor.B']:.2f}"}
fill.update({f"W{k}": v for k, v in W.items()})
tex = TEMPL
for k, v in fill.items(): tex = tex.replace("<<" + k + ">>", v)
if "<<" in tex: finish("BUILD: NOT-READY (unfilled placeholder " + re.search(r"<<\w+>>", tex).group(0) + ")", 1)
open(os.path.join(HERE, TEX), "w").write(tex)
json.dump(fill, open(os.path.join(HERE, "GQS1_printed.json"), "w"), indent=1, sort_keys=True)
P(f"note: {TEX} filled with {len(fill)} printed values")

# ------------------------------------------------------------------ Lean certificate (stated comparisons only)
def L(k): return f"(/- fact {k} -/ ({F[k]!r} : ℝ))"
T = [("halfA_over_five", f"(5 : ℝ) < {L('qw29.zA')}"), ("halfB_over_five", f"(5 : ℝ) < {L('qw29.zB')}"),
     ("halves_agree", f"|{L('qw29.zdiff')}| < 2"), ("no_heldout_slope", f"|{L('qw29.zhold')}| < 2"),
     ("halfA_positive", f"(0 : ℝ) < {L('qw29.betaA')}"), ("halfB_positive", f"(0 : ℝ) < {L('qw29.betaB')}"),
     ("full_model_over_five", f"(5 : ℝ) < {L('qw27.E.z')}"), ("satellites_over_five", f"(5 : ℝ) < {L('qw24.sq.z')}"),
     ("central_negative", f"{L('qw24.cq.s')} < 0"), ("quiescent_colder", f"{L('qw28.D.mean')} < 0 ∧ {L('qw28.D.z')} < -5"),
     ("bias_model_survives", f"(5 : ℝ) < {L('qw28.B.z')}"), ("halo_control_survives", f"(5 : ℝ) < {L('qw21.halo.z')}"),
     ("mean_residual_positive", f"(0 : ℝ) < {L('qw18.meanr.c')} ∧ (0 : ℝ) < {L('qw18.meanr.a')}")]
HEAD = ("/-\nGQS1: Lean certificate for the comparisons the GQS1 note states, and nothing else. Every number is a fact read\n"
        "by GQS1_build.py from the committed results of QW18-QW29 (marked /- fact ID -/). It certifies nothing about the\n"
        "physics, the pipeline or the lanes' twins. Information only; kappa = 1/2 FITTED; footings never pooled. Adopts nothing.\n-/\n"
        "import Mathlib\n\nnamespace {ns}\n\n")
def body(neg):
    out = []
    for name, st in T:
        s = f"¬ ({st})" if neg else st
        out.append(f"theorem {name} :\n    {s} := by norm_num [abs_lt]\n")
    return "\n".join(out)
open(os.path.join(HERE, "GQS1.lean"), "w").write(HEAD.format(ns="GQS1") + body(False) + "\nend GQS1\n")
open(os.path.join(HERE, "GQS1_MUTATE.lean"), "w").write(HEAD.format(ns="GQS1_MUTATE") + body(True) + "\nend GQS1_MUTATE\n")
P(f"Lean: {len(T)} theorems written, and the negated twin")

# ------------------------------------------------------------------ compile
rt = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "GQS1_tex_build.txt"))
if rt != 0: finish("BUILD: NOT-READY (tectonic; see GQS1_tex_build.txt)", 1)
P(f"PDF: {PDF} ({os.path.getsize(os.path.join(HERE, PDF))} bytes)")
rel = os.path.relpath(HERE, LEAN_DIR)
rl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/GQS1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/GQS1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
nerr = open(os.path.join(HERE, "compile_MUTATE.txt")).read().count("error")
P(f"Lean: GQS1.lean exit {rl} (must be 0); GQS1_MUTATE.lean exit {rm} with {nerr} errors (must fail every theorem: {len(T)})")
if rl != 0 or rm == 0 or nerr < len(T): finish("BUILD: NOT-READY (Lean)", 1)
P(f"md5 {PDF} {hashlib.md5(open(os.path.join(HERE, PDF), 'rb').read()).hexdigest()}")
finish("BUILD: READY", 0)
