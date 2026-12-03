#!/usr/bin/env python3
"""DR4XA1 deposit kit, step 1: build. Reads every number from the cited lanes' committed outputs through
DR4XA1_sources.facts() (each read path recorded), writes DR4XA1_facts.json, the note (TeX -> PDF with tectonic, cached
resources only, network denied), the Lean certificate and its mutant (every theorem negated; must NOT compile), and the
archive zip of every source file read plus each cited lane's RESULT / FROZEN_CRITERIA / DEPARTURES, with a sha256 manifest.
Ends "BUILD: FINAL" only if the PDF compiles, the certificate compiles and the mutant fails.

  python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_build.py

POST HOC synthesis, information only. No registered word changes. kappa = 1/2 FITTED. Footings never pooled.
Rule 6 stays ADOPTED. Adopts nothing.
"""
import builtins, hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "DR4XA1_dr4_excess_anatomy_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "DR4XA1_archive_2026.zip"
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "DR4XA1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode

# ------------------------------------------------------------------ facts, with every file read recorded
spec = importlib.util.spec_from_file_location("xa1src", os.path.join(HERE, "DR4XA1_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
READ = set(); _open = builtins.open
def rec_open(f, *a, **k):
    p = os.path.abspath(str(f))
    if p.startswith(ROOT + os.sep): READ.add(os.path.relpath(p, ROOT))
    return _open(f, *a, **k)
builtins.open = rec_open
try: F = dict(S.facts(ROOT))
finally: builtins.open = _open
READ |= set(getattr(S, "SOURCES", []))
F.update({"rule.reg_sig": 3.0, "rule.margin": 9.0, "rule.near_newton": 2.0, "rule.noise_small": 0.1, "rule.frame_small": 0.02,
          "rule.fr_lo": 2.0, "rule.fr_hi": 5.0})
need = ["reg.gamma.c", "reg.gamma.a", "reg.sigma.c", "reg.sigma.a", "cs1.gamma.c", "cs1.gamma.a", "sx1.close.val", "sx1.close.err",
        "of1.rho0", "of1.rho0_err", "ux1.rise", "ux1.rise_err", "ct1.D_ts", "ct1.D_ts_second", "ct1.margin_Gfaint", "ct1.margin_RUWE",
        "fr1.x13_omega", "fr1.x13_sigma", "fr1.kms150", "fr1.kms375", "bf1.bright.c", "bf1.bright_err.c", "bf1.bright.a", "bf1.bright_err.a",
        "nz1.frac.c", "nz1.frac.a", "bt1.zA", "bt1.zQ", "pma1.rb_dd", "pma1.rb_dd_err", "pma1.rb_sigma", "cp1.R0", "cp1.R0_err",
        "reg.clean_third.c", "reg.clean_third.a", "reg.clean_third_err.c", "reg.clean_third_err.a", "jm1.boost_sigma_lo", "jm1.boost_sigma_hi"]
miss = [k for k in need if k not in F]
if miss: finish(f"BUILD: FAILED (facts missing: {miss})", 1)
json.dump(F, open(os.path.join(HERE, "DR4XA1_facts.json"), "w"), indent=1, sort_keys=True)
P(f"facts: {len(F)} written to DR4XA1_facts.json; {len(READ)} source files read")
G = lambda k: float(F[k])

# ------------------------------------------------------------------ Lean certificate (arithmetic of the note's statements only)
def L(k): return f"(/- fact {k} -/ ({F[k]} : ℝ))"
TH = []
for ft in ("c", "a"):
    TH.append((f"registered_below_three_sigma_{ft}", f"0 < {L(f'reg.gamma.{ft}')} - 1 ∧ {L(f'reg.gamma.{ft}')} - 1 < {L('rule.reg_sig')} * {L(f'reg.sigma.{ft}')}"))
    TH.append((f"shell_below_250pc_{ft}", f"{L(f'cs1.gamma.{ft}')} < {L(f'reg.gamma.{ft}')}"))
    TH.append((f"clean_third_near_newton_{ft}", f"|{L(f'reg.clean_third.{ft}')} - 1| < {L('rule.near_newton')} * {L(f'reg.clean_third_err.{ft}')}"))
    TH.append((f"bright_pairs_near_newton_{ft}", f"|{L(f'bf1.bright.{ft}')}| < {L('rule.near_newton')} * {L(f'bf1.bright_err.{ft}')}"))
    TH.append((f"noise_small_{ft}", f"{L(f'nz1.frac.{ft}')} < {L('rule.noise_small')}"))
TH.append(("close_pool_excess_six_sigma", f"5.95 * {L('sx1.close.err')} ≤ {L('sx1.close.val')} ∧ {L('sx1.close.val')} ≤ 6.05 * {L('sx1.close.err')}"))
if "sx1.diff" in F:
    TH.append(("close_vs_wide_below_two_sigma", f"|{L('sx1.diff')}| < {L('rule.near_newton')} * {L('sx1.diff_err')}"))
TH.append(("flat_offset_present", f"{L('rule.reg_sig')} * {L('of1.rho0_err')} ≤ {L('of1.rho0')}"))
TH.append(("rise_about_four_sigma", f"4.05 * {L('ux1.rise_err')} ≤ {L('ux1.rise')} ∧ {L('ux1.rise')} ≤ 4.15 * {L('ux1.rise_err')}"))
TH.append(("clean_pairs_rise_below_three_sigma", f"{L('cp1.R0')} < {L('rule.reg_sig')} * {L('cp1.R0_err')}"))
TH.append(("separation_beats_angle", f"{L('ct1.D_ts')} ≤ -{L('rule.margin')} ∧ {L('ct1.D_ts_second')} ≤ -{L('rule.margin')}"))
TH.append(("faint_star_and_ruwe_beat_both", f"{L('rule.margin')} ≤ {L('ct1.margin_Gfaint')} ∧ {L('rule.margin')} ≤ {L('ct1.margin_RUWE')} ∧ {L('ct1.margin_RUWE')} < {L('ct1.margin_Gfaint')}"))
TH.append(("frame_term_small", f"{L('fr1.kms150')} < {L('fr1.kms375')} ∧ {L('fr1.kms375')} < {L('rule.frame_small')}"))
TH.append(("frame_word_undecided", f"{L('rule.fr_lo')} ≤ {L('fr1.x13_sigma')} ∧ {L('fr1.x13_sigma')} < {L('rule.fr_hi')}"))
TH.append(("motion_change_three_sigma", f"{L('rule.reg_sig')} ≤ {L('pma1.rb_sigma')} ∧ {L('pma1.rb_sigma')} < 3.05"))
TH.append(("quality_above_acceleration", f"{L('bt1.zA')} < {L('rule.reg_sig')} ∧ {L('rule.reg_sig')} ≤ {L('bt1.zQ')}"))
TH.append(("boost_below_three_sigma", f"{L('jm1.boost_sigma_lo')} ≤ {L('jm1.boost_sigma_hi')} ∧ {L('jm1.boost_sigma_hi')} < {L('rule.reg_sig')}"))
if "of1.rho_d" in F:
    TH.append(("companion_term_removes_two_thirds", f"3 * {L('of1.rho_d')} ≤ {L('of1.rho0')}"))
    TH.append(("frame_term_below_companion_velocity", f"5 * {L('fr1.kms375')} < {L('of1.sigma_d')}"))
HEAD = ("/-\nDR4XA1: Lean certificate for the arithmetic the DR4XA1 note states, and nothing else.\nEvery number is a fact read from "
        "the cited lanes' committed outputs by DR4XA1_build.py (marked /- fact ID -/); DR4XA1_audit.py checks each against\n"
        "DR4XA1_facts.json. It certifies the comparisons the note states (sigma ratios, margins, orderings). It certifies nothing\n"
        "about the physics, the lanes' code paths or their twins.\nPOST HOC, information only. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.\n-/\n"
        "import Mathlib\n\nnamespace DR4XA1\n\n")
def lean(mut):
    s = HEAD
    for nm, st in TH:
        s += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return s + "end DR4XA1\n"
open(os.path.join(HERE, "DR4XA1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "DR4XA1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the note
def pm(v, e, nd=4): return "\\ensuremath{" + f"{G(v):+.{nd}f} \\pm {G(e):.{nd}f}" + "}"
def sg(k, nd=1): return f"{G(k):.{nd}f}"
NOTE = os.path.join(HERE, "DR4XA1_note_body.tex")
body = open(NOTE).read()
import re
def sub(m):
    expr = m.group(1)
    return str(eval(expr, {"F": F, "G": G, "pm": pm, "sg": sg}))
T = re.sub(r"<<(.+?)>>", sub, body)
if "<<" in T or ">>" in T: finish("BUILD: FAILED (unfilled placeholder in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(T)
for bad in ("/Users/", "jwst_cycle", "proposal folder"):
    if bad in T: finish(f"BUILD: FAILED (forbidden string {bad!r} in the note)", 1)

# ------------------------------------------------------------------ archive: every source read + each cited lane's criteria and result
LANES = sorted({p.split("/")[1] for p in READ if p.startswith("closure_2026_12_0") and p.count("/") >= 2})
EXTRA = []
for ln in LANES:
    base = os.path.join(ROOT, *[p for p in READ if p.split("/")[1] == ln][0].split("/")[:2])
    for fn in ("FROZEN_CRITERIA.md", "RESULT.md", "DEPARTURES.md"):
        relx = os.path.relpath(os.path.join(base, fn), ROOT)
        tracked = subprocess.run(["git", "-C", ROOT, "cat-file", "-e", f"HEAD:{relx}"], capture_output=True).returncode == 0
        if os.path.isfile(os.path.join(base, fn)) and tracked: EXTRA.append(relx)   # uncommitted lane files are left out
ARCH = sorted(set(READ) | set(EXTRA) | {os.path.relpath(os.path.join(HERE, "DR4XA1_sources.py"), ROOT)})
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel in ARCH:
        b = open(os.path.join(ROOT, rel), "rb").read()
        if b"/Users/" in b: finish(f"BUILD: FAILED (home path in {rel})", 1)
        z.writestr(f"DR4XA1/{rel}", b); MANI[rel] = hashlib.sha256(b).hexdigest()
json.dump(MANI, open(os.path.join(HERE, "DR4XA1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files from {len(LANES)} lane folders in {ZIP}")

# ------------------------------------------------------------------ compile
rt = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "DR4XA1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see DR4XA1_tex_build.txt)", 1)
P(f"PDF: {PDF} ({os.path.getsize(os.path.join(HERE, PDF))} bytes), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/DR4XA1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/DR4XA1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
P(f"Lean: DR4XA1.lean exit {rl} (must be 0); DR4XA1_MUTATE.lean exit {rm} (must not be 0)")
if rl != 0 or rm == 0: finish("BUILD: FAILED (Lean)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
