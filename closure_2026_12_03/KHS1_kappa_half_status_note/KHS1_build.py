#!/usr/bin/env python3
"""KHS1 deposit kit, step 1: build. Reads every number, word and quoted sentence from the cited lanes' committed files
through KHS1_sources.facts() (each read path recorded), writes KHS1_facts.json, the note (TeX -> PDF with tectonic,
cached resources only, network denied), the Lean certificate and its mutant (every theorem negated; must fail on every
theorem), and the archive zip of every source file read plus each cited lane's FROZEN_CRITERIA / RESULT / FORMULAS /
DEPARTURES / AMENDMENT files and Lean files (only files tracked at HEAD) and the kit, with a sha256 manifest. Ends
"BUILD: FINAL" only if the PDF compiles, the certificate compiles and the mutant fails on every theorem.

  python3 -I -B closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_build.py

A status note, information only. No registered word changes. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import builtins, glob, hashlib, importlib.util, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "KHS1_kappa_half_status_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "KHS1_archive_2026.zip"
FORBID = ("/" "Users/", "cold dark matter", "CDM-like", "jwst_cycle", "proposal folder")
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "KHS1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode, txt
def tracked(rel): return subprocess.run(["git", "-C", ROOT, "cat-file", "-e", f"HEAD:{rel}"], capture_output=True).returncode == 0

# ------------------------------------------------------------------ facts, with every file read recorded
spec = importlib.util.spec_from_file_location("khs1src", os.path.join(HERE, "KHS1_sources.py"))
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
F.update({"rule.half": 0.5, "rule.two": 2.0, "rule.one": 1.0, "rule.round": 0.006})
json.dump(F, open(os.path.join(HERE, "KHS1_facts.json"), "w"), indent=1, sort_keys=True)
P(f"facts: {len(F)} written to KHS1_facts.json; {len(READ)} source files read")
G = lambda k: float(F[k])

# ------------------------------------------------------------------ Lean certificate (the comparisons the note states)
def L(k): return f"(/- fact {k} -/ ({F[k]} : ℝ))"
NN = "norm_num [abs_lt, abs_le]"
TH = []   # (name, statement, tactic)
# every standard isotropic length's kappa differs from 1/2 and lies in the printed range (KFP1 section 6)
for r in ("R1", "R2", "R3", "R4", "R5", "R6", "R7"):
    TH.append((f"kfp1_{r}_not_half_and_in_range", f"{L(f'kfp1.{r}.kappa')} ≠ {L('rule.half')} ∧ {L('kfp1.range_lo')} ≤ {L(f'kfp1.{r}.kappa')} ∧ {L(f'kfp1.{r}.kappa')} ≤ {L('kfp1.range_hi')}", NN))
PI = "rw [abs_lt]; constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]"
# each printed decimal agrees with its closed form (KFP1 section 6; KVR1 table), using 3.141592 < pi < 3.141593
CLOSED = {"kfp1.R1.kappa": "{k} ^ 2 - Real.pi", "kfp1.R2.kappa": "3 * {k} ^ 2 - 2 * Real.pi", "kfp1.R3.kappa": "3 * {k} ^ 2 - 8 * Real.pi",
          "kfp1.R4.kappa": "3 * Real.pi * {k} ^ 2 - 8", "kfp1.R5.kappa": "4 * Real.pi * {k} ^ 2 - 1", "kfp1.R6.kappa": "3 * {k} ^ 2 - 2 * Real.pi",
          "kfp1.R7.kappa": "3 * {k} ^ 2 - Real.pi", "kvr1.R07.kappa.c": "3 * {k} ^ 2 - 32 * Real.pi", "kvr1.R19.kappa.c": "3 * {k} ^ 2 - 4 * Real.pi",
          "kav1.exp.c": "{k} ^ 2 - 4 * Real.pi"}
for key, form in CLOSED.items():
    TH.append(("closed_form_" + key.replace(".", "_"), f"|{form.format(k=L(key))}| < 0.003", PI))
TH.append(("kfp1_full_sky_is_R1", f"{L('kfp1.C3.kappa')} = {L('kfp1.R1.kappa')} ∧ {L('kfp1.C3.kappa')} ≠ {L('rule.half')}", NN))
TH.append(("kfp1_range_excludes_half_only_by_value", f"{L('kfp1.range_lo')} < {L('rule.half')} ∧ {L('rule.half')} < {L('kfp1.range_hi')}", NN))
TH.append(("kfp1_relativistic_speed_below_c", f"{L('kfp1.K3.v')} < {L('rule.one')}", NN))
TH.append(("kfp1_sqrt5_over_3", f"|{L('kfp1.K3.v')} ^ 2 - 5 / 9| < 0.0002", NN))
TH.append(("kfp1_audit_clean_and_lean_ran", f"{L('kfp1.audit_failed')} = 0 ∧ {L('kfp1.lean_exit')} = 0 ∧ {L('kfp1.mutant_exit')} ≠ 0 ∧ {L('kfp1.n_theorems')} = 32", NN))
# measurements: 1/2 sits within 2 sigma of each CFG493 value, with the sigma distance PAS prints
TH.append(("half_within_two_sigma_canonical", f"({L('rule.half')} - {L('meas.c')}) / {L('meas.c_err')} < {L('rule.two')} ∧ |({L('rule.half')} - {L('meas.c')}) / {L('meas.c_err')} - {L('pas.sig.c')}| < {L('rule.round')}", NN))
TH.append(("half_within_two_sigma_alt", f"({L('rule.half')} - {L('meas.a')}) / {L('meas.a_err')} < {L('rule.two')} ∧ |({L('rule.half')} - {L('meas.a')}) / {L('meas.a_err')} - {L('pas.sig.a')}| < {L('rule.round')}", NN))
# KVR1: the independent determinate rules all exceed 1, so none is 1/2; the rule counts add to 19
for r in F["kvr1.det_ids"].split():
    TH.append((f"kvr1_{r}_not_half", f"{L('rule.one')} < {L(f'kvr1.{r}.kappa.c')} ∧ {L('rule.one')} < {L(f'kvr1.{r}.kappa.a')}", NN))
TH.append(("kvr1_classes_add_to_nineteen", f"{L('kvr1.n_det')} + 1 + {L('kvr1.n_menu')} + {L('kvr1.n_trade')} + {L('kvr1.n_no_number')} = {L('kvr1.n_rules')} ∧ {L('kvr1.n_rules')} = 19", NN))
TH.append(("kvr1_not_independent_row_not_half", f"{L('kvr1.R09.kappa.c')} ≠ {L('rule.half')}", NN))
TH.append(("kvr1_menu_options_bracket_half", f"{L('kvr1.verlinde.c_lo')} < {L('rule.half')} ∧ {L('rule.half')} < {L('kvr1.verlinde.c_hi')} ∧ {L('rule.half')} < {L('kvr1.cube.c')}", NN))
# KAV1: the two finite kernels miss 1/2 on both footings; the needed vacuum integral
TH.append(("kav1_rar_kernel_misses", f"{L('kav1.rar.c')} ≠ {L('rule.half')} ∧ {L('kav1.rar.a')} ≠ {L('rule.half')}", NN))
TH.append(("kav1_exponential_carrier_misses", f"{L('kav1.exp.c')} ≠ {L('rule.half')} ∧ {L('kav1.exp.a')} ≠ {L('rule.half')}", NN))
TH.append(("kav1_needed_delta_is_32pi", f"|32 * Real.pi - {L('kav1.delta_need')}| < 0.06",
           PI))
TH.append(("kav1_rar_short_by_printed_factor", f"|{L('kav1.delta_need')} / {L('kav1.delta_rar')} - {L('kav1.delta_factor')}| < 0.05 ∧ {L('kav1.delta_rar')} < {L('kav1.delta_need')}", NN))
TH.append(("kav1_checks_all_pass", f"{L('kav1.checks_pass')} = {L('kav1.checks_all')}", NN))
# KME1: the engine's counts
TH.append(("kme1_half_landings_split", f"{L('kme1.n_half_consistent')} + {L('kme1.n_half_inconsistent')} = {L('kme1.n_half_all')}", NN))
TH.append(("kme1_all_five_trivialA", f"{L('kme1.n_trivialA')} = {L('kme1.n_half_consistent')} ∧ {L('kme1.n_nontrivial')} = 0 ∧ {L('kme1.n_surplus')} = 0", NN))
TH.append(("kme1_consistent_subset", f"{L('kme1.n_consistent')} < {L('kme1.n_mutants')} ∧ {L('kme1.n_half_consistent')} < {L('kme1.n_consistent')}", NN))
TH.append(("kme1_half_not_special", f"{L('kme1.n_half_consistent')} < {L('kme1.null_mean')} ∧ {L('kme1.decoy_half')} < {L('kme1.decoy_2')} ∧ {L('kme1.decoy_2')} < {L('kme1.decoy_1')} ∧ {L('kme1.frozen_level')} < {L('kme1.null_p')}", NN))
TH.append(("kme1_lean_ran", f"{L('kme1.lean_exit')} = 0 ∧ {L('kme1.mutant_exit')} ≠ 0", NN))
HEAD = ("/-\nKHS1: Lean certificate for the comparisons the KHS1 note states, and nothing else.\nEvery number is a fact read from "
        "the cited lanes' committed files by KHS1_build.py (marked /- fact ID -/); KHS1_audit.py checks each against\n"
        "KHS1_facts.json. It certifies the stated comparisons (each printed kappa differs from 1/2, counts add up, orderings,\n"
        "sigma distances within rounding). It certifies nothing about the physics or the lanes' code.\n"
        "kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.\n-/\nimport Mathlib\n\nnamespace KHS1\n\n")
def lean(mut):
    s = HEAD
    for nm, st, tac in TH:
        if mut:
            s += f"theorem {nm} :\n    ¬ ({st}) := by {NN}\n\n"
        else:
            s += f"theorem {nm} :\n    {st} := by {tac}\n\n"
    return s + "end KHS1\n"
open(os.path.join(HERE, "KHS1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "KHS1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the note
def tx(s):
    s = str(s)
    for a, b in (("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("_", r"\_"), ("#", r"\#"), ("^", r"\^{}"), ("~", r"\~{}")):
        s = s.replace(a, b)
    return s
def n(k, nd=4): return f"{G(k):.{nd}f}"
def i(k): return f"{int(G(k)):,}"
def q(k): return tx(F[k])
def pe(k, nd=4):
    m, e = f"{G(k):.{nd}e}".split("e"); return f"{m}\\times10^{{{int(e)}}}"
body = open(os.path.join(HERE, "KHS1_note_body.tex")).read()
env = {"F": F, "G": G, "n": n, "i": i, "q": q, "tx": tx, "pe": pe, "NTH": len(TH)}
T = re.sub(r"<<(.+?)>>", lambda m: str(eval(m.group(1), env)), body)
if "<<" in T or ">>" in T: finish("BUILD: FAILED (unfilled placeholder in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(T)
low = T.lower()
for bad in FORBID:
    if bad.lower() in low: finish(f"BUILD: FAILED (forbidden string {bad!r} in the note)", 1)

# ------------------------------------------------------------------ archive
LANES = sorted({os.path.dirname(p) for p in READ if p.startswith("closure_2026_12_03/") and p.count("/") >= 2 and not p.startswith("closure_2026_12_03/KHS1")})
EXTRA = []
for d in LANES:
    for fp in sorted(glob.glob(os.path.join(ROOT, d, "*.md")) + glob.glob(os.path.join(ROOT, d, "*.lean"))):
        fn = os.path.basename(fp); relx = os.path.relpath(fp, ROOT)
        if fn in ("FROZEN_CRITERIA.md", "RESULT.md", "FORMULAS.md", "DEPARTURES.md") or fn.endswith(".lean") or re.match(r"(AMENDMENT|ADDENDUM).*\.md$", fn):
            if tracked(relx): EXTRA.append(relx)          # uncommitted lane files are left out
KIT = [os.path.relpath(os.path.join(HERE, f), ROOT) for f in ("FROZEN_CRITERIA.md", "KHS1_sources.py", "KHS1_note_body.tex", "KHS1_build.py", "KHS1.lean", "KHS1_MUTATE.lean", "KHS1_facts.json")]
KIT += [os.path.relpath(os.path.join(HERE, f), ROOT) for f in ("DEPARTURES.md",) if os.path.isfile(os.path.join(HERE, f))]
ARCH = sorted(set(READ) | set(EXTRA) | set(KIT))
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel in ARCH:
        b = open(os.path.join(ROOT, rel), "rb").read()
        if b"/" b"Users/" in b: finish(f"BUILD: FAILED (home path in {rel})", 1)
        zi = zipfile.ZipInfo(f"KHS1/{rel}", date_time=(2026, 12, 3, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[rel] = hashlib.sha256(b).hexdigest()
json.dump(MANI, open(os.path.join(HERE, "KHS1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files ({len(EXTRA)} lane criteria / result / formulas / departures / Lean files) in {ZIP}")

# ------------------------------------------------------------------ compile
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "KHS1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see KHS1_tex_build.txt)", 1)
try:
    import fitz
    npages = len(fitz.open(os.path.join(HERE, PDF)))
except Exception:
    npages = "?"
P(f"PDF: {PDF} ({npages} pages), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/KHS1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/KHS1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
nerr = len({int(m.group(1)) for m in re.finditer(r"KHS1_MUTATE\.lean:(\d+):\d+: error", tm)})
P(f"Lean: KHS1.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {nerr} of {len(TH)} (must be all)")
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or nerr < len(TH): finish("BUILD: FAILED (Lean)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
