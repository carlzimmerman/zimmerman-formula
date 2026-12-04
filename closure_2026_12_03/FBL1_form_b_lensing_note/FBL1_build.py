#!/usr/bin/env python3
"""FBL1 deposit kit, step 1: build. Reads every number from the cited lanes' committed files through
FBL1_sources.facts() (each read path recorded), writes FBL1_facts.json, the note (TeX -> PDF with tectonic, cached
resources only, network denied), the Lean certificate and its mutant (every theorem negated; must fail on every theorem),
and the archive zip of every source file read plus each cited lane's FROZEN_CRITERIA / RESULT / DEPARTURES / AMENDMENT
files (only files tracked at HEAD) and the kit, with a sha256 manifest. Ends "BUILD: FINAL" only if the PDF compiles,
the certificate compiles and the mutant fails on every theorem.

  python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_build.py

A negative result, information only. No registered word changes. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import builtins, glob, hashlib, importlib.util, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "FBL1_form_b_lensing_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "FBL1_archive_2026.zip"
FORBID = ("/" "Users/", "cold dark matter", "CDM-like", "jwst_cycle", "proposal folder")
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "FBL1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode, txt
def tracked(rel): return subprocess.run(["git", "-C", ROOT, "cat-file", "-e", f"HEAD:{rel}"], capture_output=True).returncode == 0

# ------------------------------------------------------------------ facts, with every file read recorded
spec = importlib.util.spec_from_file_location("fbl1src", os.path.join(HERE, "FBL1_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
READ = set(); _open = builtins.open
def rec_open(f, *a, **k):
    p = os.path.abspath(str(f))
    if p.startswith(ROOT + os.sep): READ.add(os.path.relpath(p, ROOT))
    return _open(f, *a, **k)
builtins.open = rec_open
try: F = dict(S.facts(ROOT))
finally: builtins.open = _open
READ |= set(S.SOURCES)
F.update({"rule.group_line": 2.0, "rule.z_line": 2.0, "rule.dof": 48.0, "rule.chi2_mult": 3.0, "rule.zero": 0.0, "rule.one": 1.0})
json.dump(F, open(os.path.join(HERE, "FBL1_facts.json"), "w"), indent=1, sort_keys=True)
P(f"facts: {len(F)} written to FBL1_facts.json; {len(READ)} source files read")
G = lambda k: float(F[k])

# ------------------------------------------------------------------ Lean certificate (the comparisons the note states)
def L(k): return f"(/- fact {k} -/ ({F[k]} : ℝ))"
TH = []
for ft in ("c", "a"):
    TH.append((f"iso1_beyond_half_mpc_short_{ft}", f"{L('rule.group_line')} < {L(f'iso1.{ft}.g05_sig')} ∧ {L('rule.group_line')} < {L(f'iso1.{ft}.g13_sig')} ∧ {L('rule.zero')} < {L(f'iso1.{ft}.g05')} ∧ {L('rule.zero')} < {L(f'iso1.{ft}.g13')}"))
    TH.append((f"iso1_chi2_far_above_dof_{ft}", f"{L('rule.chi2_mult')} * {L('rule.dof')} < {L(f'iso1.{ft}.chi2')} ∧ {L('rule.chi2_mult')} * {L('rule.dof')} < {L(f'iso1.fav.{ft}.chi2')}"))
    TH.append((f"shortfall_grew_through_the_chain_{ft}", f"{L(f'fbr1.pre.{ft}.g05')} < {L(f'fbr1.aud.{ft}.g05')} ∧ {L(f'fbr1.aud.{ft}.g05')} < {L(f'iso1.{ft}.g05')}"))
    TH.append((f"fbr1_every_stage_beyond_line_{ft}", f"{L('rule.group_line')} < {L(f'fbr1.pre.{ft}.g05_sig')} ∧ {L('rule.group_line')} < {L(f'fbr1.aud.{ft}.g05_sig')} ∧ {L('rule.group_line')} < {L(f'fbr1.fav.{ft}.g05_sig')}"))
    TH.append((f"osk1_fit_inadequate_{ft}", f"2 * {L('rule.dof')} < {L(f'osk1.{ft}.chi2')} ∧ {L('rule.one')} < {L(f'osk1.{ft}.mlo')}"))
    TH.append((f"osk1_overshoots_inside_{ft}", f"{L(f'osk1.{ft}.g015')} < {L('rule.zero')} ∧ {L(f'osk1.{ft}.g028')} < {L('rule.zero')} ∧ {L(f'osk1.{ft}.g015_sig')} < -{L('rule.group_line')} ∧ {L(f'osk1.{ft}.g028_sig')} < -{L('rule.group_line')}"))
    TH.append((f"osk1_still_short_outside_{ft}", f"{L('rule.group_line')} < {L(f'osk1.{ft}.g05_sig')} ∧ {L('rule.group_line')} < {L(f'osk1.{ft}.g13_sig')}"))
    TH.append((f"osk1_clusters_not_repaired_{ft}", f"{L('rule.z_line')} < {L(f'osk1.z.{ft}.f034.h672')} ∧ {L('rule.z_line')} < {L(f'osk1.z.{ft}.f0615.h672')} ∧ {L('rule.z_line')} < {L(f'osk1.zhi.{ft}.f034.h672')} ∧ {L('rule.z_line')} < {L(f'osk1.zhi.{ft}.f0615.h672')}"))
    TH.append((f"osk1_clusters_moved_{ft}", f"{L(f'osk1.z.{ft}.f034.h672')} < {L('osk1.z.m1.f034.h672')}"))
    TH.append((f"osk1_mass_budget_exceeded_{ft}", f"{L('rule.zero')} < {L(f'osk1.budget.{ft}.TA')} ∧ {L(f'osk1.budget.{ft}.TA')} < {L(f'osk1.budget.{ft}.TB')}"))
    TH.append((f"crl1_upper_bound_worse_{ft}", f"{L(f'iso1.{ft}.g05')} < {L(f'crl1.U.{ft}.g05')} ∧ {L(f'iso1.{ft}.chi2')} < {L(f'crl1.U.{ft}.chi2')} ∧ {L(f'iso1.{ft}.chi2')} < {L(f'crl1.M.{ft}.chi2')}"))
    TH.append((f"crl1_outer_moves_little_{ft}", f"{L(f'iso1.{ft}.g13')} - {L(f'crl1.U.{ft}.g13')} ≤ {L('crl1.g13_move_max')} ∧ {L('rule.zero')} < {L(f'crl1.U.{ft}.g13')}"))
    TH.append((f"crl1_best_fraction_fails_{ft}", f"{L('rule.chi2_mult')} * {L('rule.dof')} < {L(f'crl1.best.{ft}.chi2')}"))
    cells = ("f034h672", "f034h686", "f0615h672", "f0615h686")
    TH.append((f"rtg13_generous_shift_every_cell_above_line_{ft}", " ∧ ".join(f"{L('rule.z_line')} < {L(f'rtg13.shiftgen.{ft}.{c}')}" for c in cells)))
    TH.append((f"rtg13_strict_above_generous_{ft}", " ∧ ".join(f"{L(f'rtg13.shiftgen.{ft}.{c}')} < {L(f'rtg13.shiftstr.{ft}.{c}')}" for c in cells)))
    TH.append((f"rtg13_widened_h672_above_line_{ft}", f"{L('rule.z_line')} < {L(f'rtg13.widengen.{ft}.f034h672')} ∧ {L('rule.z_line')} < {L(f'rtg13.widengen.{ft}.f0615h672')} ∧ {L(f'rtg13.widengen.{ft}.f0615h686')} ≤ {L('rule.z_line')}"))
TH.append(("rtg13_widened_easy_h686_just_below_line", f"{L('rtg13.widengen.c.f0615h686_exact')} < {L('rule.z_line')} ∧ {L('rtg13.widengen.a.f0615h686')} < {L('rule.z_line')}"))
for ft in ("c", "a"):
    TH.append((f"rtg13_widened_h672_margin_{ft}", f"{L('rtg13.widen_margin_lo')} ≤ {L(f'rtg13.widengen.{ft}.f0615h672')} - {L('rule.z_line')} ∧ {L(f'rtg13.widengen.{ft}.f0615h672')} - {L('rule.z_line')} ≤ {L('rtg13.widen_margin_hi')}"))
TH.append(("fbr1_favourable_outer_group_short", f"{L('rule.zero')} < {L('fbr1.fav.c.g13')} ∧ {L('rule.group_line')} < {L('fbr1.fav.c.g13_sig')}"))
TH.append(("rtg13_carriers_must_grow_to_reach_line", f"{L('rule.one')} < {L('rtg13.scale.shift.easy_lo')} ∧ {L('rtg13.scale.shift.easy_hi')} < {L('rtg13.scale.shift.head')}"))
TH.append(("rtg13_base_equals_osk1_base", f"|{L('rtg13.z0.c')} - {L('osk1.z.m1.f034.h672')}| < 0.005"))
TH.append(("fbr1_krr1_truncated_further_short", f"{L('fbr1.pre.c.g05')} < {L('fbr1.krr.c.g05')} ∧ {L('fbr1.fav.c.g05')} < {L('fbr1.unc.c.g05')}"))
HEAD = ("/-\nFBL1: Lean certificate for the comparisons the FBL1 note states, and nothing else.\nEvery number is a fact read from "
        "the cited lanes' committed files by FBL1_build.py (marked /- fact ID -/); FBL1_audit.py checks each against\n"
        "FBL1_facts.json. It certifies the stated comparisons (groups beyond the 2-sigma line, Z above 2, orderings, signs).\n"
        "It certifies nothing about the physics or the lanes' code.\nkappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.\n-/\n"
        "import Mathlib\n\nnamespace FBL1\n\n")
def lean(mut):
    s = HEAD
    for nm, st in TH:
        s += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return s + "end FBL1\n"
open(os.path.join(HERE, "FBL1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "FBL1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the note
def v(k, nd=3): return f"{G(k):+.{nd}f}"
def n(k, nd=3): return f"{G(k):.{nd}f}"
def s(k): return f"{G(k):+.1f}"
def pe(k):
    m, e = str(F[k]).split("e"); return f"{m}\\times10^{{{int(e)}}}"
body = open(os.path.join(HERE, "FBL1_note_body.tex")).read()
env = {"F": F, "G": G, "v": v, "n": n, "s": s, "pe": pe, "NTH": len(TH)}
T = re.sub(r"<<(.+?)>>", lambda m: str(eval(m.group(1), env)), body)
if "<<" in T or ">>" in T: finish("BUILD: FAILED (unfilled placeholder in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(T)
low = T.lower()
for bad in FORBID:
    if bad.lower() in low: finish(f"BUILD: FAILED (forbidden string {bad!r} in the note)", 1)

# ------------------------------------------------------------------ archive
LANES = sorted({os.path.dirname(p) for p in READ if p.startswith("closure_2026_12_03/") and p.count("/") >= 2})
EXTRA = []
for d in LANES:
    for fp in sorted(glob.glob(os.path.join(ROOT, d, "*.md"))):
        fn = os.path.basename(fp); relx = os.path.relpath(fp, ROOT)
        if fn in ("FROZEN_CRITERIA.md", "RESULT.md", "DEPARTURES.md") or re.match(r"(AMENDMENT|ADDENDUM).*\.md$", fn):
            if tracked(relx): EXTRA.append(relx)          # uncommitted lane files are left out
KIT = [os.path.relpath(os.path.join(HERE, f), ROOT) for f in ("FROZEN_CRITERIA.md", "FBL1_sources.py", "FBL1_note_body.tex", "FBL1_build.py", "FBL1.lean", "FBL1_MUTATE.lean", "FBL1_facts.json")]
KIT += [os.path.relpath(os.path.join(HERE, f), ROOT) for f in ("DEPARTURES.md",) if os.path.isfile(os.path.join(HERE, f))]
ARCH = sorted(set(READ) | set(EXTRA) | set(KIT))
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel in ARCH:
        b = open(os.path.join(ROOT, rel), "rb").read()
        if b"/" b"Users/" in b: finish(f"BUILD: FAILED (home path in {rel})", 1)
        zi = zipfile.ZipInfo(f"FBL1/{rel}", date_time=(2026, 12, 3, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[rel] = hashlib.sha256(b).hexdigest()
json.dump(MANI, open(os.path.join(HERE, "FBL1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files ({len(EXTRA)} lane criteria / result / departures / amendment files) in {ZIP}")

# ------------------------------------------------------------------ compile
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "FBL1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see FBL1_tex_build.txt)", 1)
try:
    import fitz
    npages = len(fitz.open(os.path.join(HERE, PDF)))
except Exception:
    npages = "?"
P(f"PDF: {PDF} ({npages} pages), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/FBL1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/FBL1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
nerr = len({int(m.group(1)) for m in re.finditer(r"FBL1_MUTATE\.lean:(\d+):\d+: error", tm)})
P(f"Lean: FBL1.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {nerr} of {len(TH)} (must be all)")
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or nerr < len(TH): finish("BUILD: FAILED (Lean)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
