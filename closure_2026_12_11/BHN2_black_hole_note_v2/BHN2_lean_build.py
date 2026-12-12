#!/usr/bin/env python3
"""BHN2 (version 2 of the black-hole note): rebuild every Lean declaration the note prints, from zero, at the note's pin.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Adapted from closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_lean_build.py (itself adapted from
closure_2026_12_11/BHW1_hole_wide_chart/build_bhw1.py); the method is kept.

  nice -n 17 python3 -I -B BHN2_lean_build.py <empty work folder outside the repository>

1. Extracts the pin's Lean sources with `git archive <pin>` (the Lean project tree and the lane folders whose Lean
   files the note prints) into <work>/src. Nothing is read from the working tree except this kit's own Lean files
   (BHN2_Cited.lean and lean_twins/), whose SHA-256 is logged.
2. Compiles, from source and one Lean process at a time, the import closure of BHN2_Cited.lean into <work>/out.
   The record's own lake build folder is OFF the search path: only Mathlib and its dependencies are pre-compiled.
   The Mathlib revision of the pin's lake-manifest.json must equal the one on the search path.
3. Compiles BHN2_Cited.lean, which prints the axioms of every name the TeX prints, by its full name; every printed
   axiom list must be [propext, Classical.choice, Quot.sound] or a subset of it.
4. Source scan of every compiled source (comments and doc strings removed first) for sorry / admit / axiom /
   native_decide / unsafe / implemented_by.
5. Twins, each must FAIL with an error in the twin file: BHS1_A7_MUTATE.lean and BHS1_A11_MUTATE.lean read from the
   pin, and the kit's lean_twins/*.lean (a printed statement with one hypothesis dropped or one value changed); each
   kit twin's control (lean_twins/controls/) must compile.
Writes BHN2_lean_build.out, BHN2_lean_axioms.out and BHN2_lean_twins.out (paths sanitized) and ends with
"BHN2 LEAN BUILD OK" only if every step holds. Peak memory is read per Lean process with /usr/bin/time -l."""
import glob, hashlib, io, json, os, re, subprocess, sys, tarfile, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ID = "BHN2"
LEANREL = "fable_independent_2026/lean_2026"
LANES = ["closure_2026_12_11/HIL1_hilbert_variation", "closure_2026_12_11/FEQ1_field_equations",
         "closure_2026_12_11/BHW1_hole_wide_chart", "closure_2026_12_11/NVA1_nonvacuity_audit",
         "closure_2026_12_11/SRA1_static_reduction_from_action",
         "closure_2026_12_11/GCW1_gravity_certificate_witness",
         "closure_2026_12_11/GCW1_gravity_certificate_witness/gravcert_src",
         "closure_2026_12_10/FPC1_first_principles_chain", "closure_2026_12_10/BHR1_black_hole_relations"]
ARCH = [l for l in LANES if not l.endswith("/gravcert_src")]   # gravcert_src is inside GCW1's folder
PIN = open(os.path.join(HERE, ID + "_pin.txt")).read().split()[0]
CITED = os.path.join(HERE, ID + "_Cited.lean")
STD = "[propext, Classical.choice, Quot.sound]"
STDSET = {"propext", "Classical.choice", "Quot.sound"}
if len(sys.argv) != 2: sys.exit(__doc__)
WORK = os.path.abspath(sys.argv[1]); SRC = os.path.join(WORK, "src"); OUT = os.path.join(WORK, "out")


def san(s):
    return (s.replace(SRC + "/", "<pin>/").replace(OUT, "<out>").replace(WORK, "<work>").replace(ROOT + "/", "")
            .replace(os.path.expanduser("~"), "<home>"))


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


if os.path.commonpath([WORK, ROOT]) == ROOT: sys.exit("the work folder must be outside the repository")
if os.path.exists(WORK) and os.listdir(WORK): sys.exit("the work folder must be empty")
os.makedirs(SRC); os.makedirs(OUT)
arc = subprocess.run(["git", "-C", ROOT, "archive", "--format=tar", PIN, LEANREL] + ARCH, capture_output=True)
if arc.returncode: sys.exit("git archive failed: " + arc.stderr.decode()[-500:])
with tarfile.open(fileobj=io.BytesIO(arc.stdout)) as t:
    t.extractall(SRC, filter="data")
LEANROOT = os.path.join(SRC, LEANREL)

# ---- module index: the pin's Lean tree (dotted names), then the lane folders (flat names), then the kit ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in (".lake", "build")]
    for f in fn:
        if f.endswith(".lean"):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, "."), (os.path.join(dp, f), LEANROOT))
dup = []
for d in [os.path.join(SRC, l) for l in LANES] + [HERE]:
    for p in sorted(glob.glob(os.path.join(d, "*.lean"))):
        name = os.path.basename(p)[:-5]
        if name in index:
            if sha(p) != sha(index[name][0]): dup.append(name)
            continue
        index[name] = (p, d)
imp_re = re.compile(r"^\s*(?:public\s+)?import\s+([A-Za-z0-9_.']+)", re.M)
order, seen, missing = [], set(), set()


def visit(m, stack=()):
    if m in seen: return
    if m not in index:
        if not m.startswith(("Mathlib", "Init", "Std", "Lean", "Batteries", "Aesop", "Qq", "ProofWidgets", "Plausible",
                             "LeanSearchClient", "ImportGraph")): missing.add(m)
        return
    if m in stack: sys.exit("import cycle at " + m)
    for i in imp_re.findall(open(index[m][0], encoding="utf-8").read()): visit(i, stack + (m,))
    seen.add(m); order.append(m)


visit(ID + "_Cited")
record = [m for m in order if m != ID + "_Cited"]
env = dict(os.environ, LEAN_NUM_THREADS="2")
here_root = os.path.join(ROOT, LEANREL)
base = subprocess.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=here_root, capture_output=True, text=True).stdout.strip()
base = ":".join(p for p in base.split(":") if not p.startswith(here_root + "/.lake/build"))
leanb = subprocess.run(["lake", "env", "which", "lean"], cwd=here_root, capture_output=True, text=True).stdout.strip()
env["LEAN_PATH"] = OUT + ":" + base
ver = subprocess.run([leanb, "--version"], capture_output=True, text=True).stdout.strip()
mrev_pin = [p.get("rev") for p in json.load(open(os.path.join(LEANROOT, "lake-manifest.json")))["packages"] if p.get("name") == "mathlib"]
mrev_path = [p.get("rev") for p in json.load(open(os.path.join(here_root, "lake-manifest.json")))["packages"] if p.get("name") == "mathlib"]
tc_pin = open(os.path.join(LEANROOT, "lean-toolchain")).read().strip()
twin_files = sorted(glob.glob(os.path.join(HERE, "lean_twins", "*.lean")))
ctrl_files = sorted(glob.glob(os.path.join(HERE, "lean_twins", "controls", "*.lean")))
H = "# BHN2 (version 2 of the black-hole note). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
log = [H, "# pin: " + PIN, "# toolchain: " + ver + "; pin's lean-toolchain: " + tc_pin,
       "# Mathlib revision: pin's lake-manifest.json " + str(mrev_pin) + "; on the search path " + str(mrev_path),
       "# sources: git archive of the pin into <pin>; kit file " + ID + "_Cited.lean sha256 " + sha(CITED),
       "# kit twins: " + "; ".join("%s %s" % (san(p), sha(p)) for p in twin_files + ctrl_files),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       "# LEAN_NUM_THREADS=2; nice -n 10 inside nice -n 17; one lean process at a time; <out> empty at the start",
       "# modules in the import closure of %s_Cited: %d; names with two different sources: %s; imports not found: %s"
       % (ID, len(record), ", ".join(dup) or "none", ", ".join(sorted(missing)) or "none"),
       "# format: <module> exit <code> <wall seconds>s rss <peak MB> errors <n> sorry-warnings <n> source <path>"]
ok = mrev_pin == mrev_path and bool(mrev_pin) and not missing
if not ok: log.append("MATHLIB REVISION MISMATCH OR MISSING IMPORT")
peak = [0]


def run_lean(args):
    t0 = time.time()
    r = subprocess.run(["/usr/bin/time", "-l", "nice", "-n", "10", leanb] + args, env=env, capture_output=True, text=True)
    m = re.search(r"(\d+)\s+maximum resident set size", r.stderr)
    rss = int(m.group(1)) // (1024 * 1024) if m else -1
    peak[0] = max(peak[0], rss)
    err = re.sub(r"(?s)\n\s*\d+\.\d+ real.*$", "", r.stderr)
    return r.returncode, time.time() - t0, rss, r.stdout + err


def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace(".", os.sep) + ".olean"); os.makedirs(os.path.dirname(dst), exist_ok=True)
    return run_lean(["-R", root, "-o", dst, path])


t_all = time.time()
nmod = 0
for m in record if ok else []:
    path, root = index[m]
    rc, dt, rss, txt = compile_mod(m, path, root)
    ne = len(re.findall(r": error", txt)); ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append("%s exit %d %ds rss %d errors %d sorry-warnings %d source %s" % (m, rc, dt, rss, ne, ns, san(path)))
    print(log[-1], flush=True)
    if rc != 0 or ns or ne: ok = False; break
    nmod += 1

ax = []
cited_txt = open(CITED, encoding="utf-8").read()
cited = re.findall(r"^#print axioms (\S+)", cited_txt, re.M)
if ok:
    rc, dt, rss, txt = compile_mod(ID + "_Cited", CITED, HERE)
    ax = [re.sub(r"^.*?: info: ", "", l) for l in txt.splitlines() if "depends on axioms" in l or "does not depend on any axioms" in l]

    def std_ok(l):
        if "does not depend on any axioms" in l: return True
        m = re.search(r"depends on axioms: \[(.*)\]$", l)
        return bool(m) and set(a.strip() for a in m.group(1).split(",")) <= STDSET
    std = [l for l in ax if l.endswith("depends on axioms: " + STD)]
    noax = [l for l in ax if "does not depend on any axioms" in l]
    sub = [l for l in ax if std_ok(l) and l not in std and l not in noax]
    other = [l for l in ax if not std_ok(l)]
    errs = [l for l in txt.splitlines() if ": error" in l]
    log.append("%s_Cited exit %d %ds rss %d; print lines %d (distinct names %d); axiom lines %d: exactly standard %d, a strict subset %d, none %d, other %d; sorryAx %d; errors %d" %
               (ID, rc, dt, rss, len(cited), len(set(cited)), len(ax), len(std), len(sub), len(noax), len(other), txt.count("sorryAx"), len(errs)))
    for e in errs[:10]: log.append("  " + san(e)[:300])
    if rc != 0 or len(ax) != len(cited) or other or "sorryAx" in txt or errs: ok = False
    open(os.path.join(HERE, ID + "_lean_axioms.out"), "w").write(
        H + "\n# pin " + PIN + "; every name the note prints, by its full name (" + ID + "_Cited.lean, sha256 " + sha(CITED) + "), compiled from zero\n"
        + "# lines %d; exactly %s: %d; a strict subset: %d; no axioms: %d; other: %d; sorryAx: %d\n" % (len(ax), STD, len(std), len(sub), len(noax), len(other), txt.count("sorryAx"))
        + "\n".join(ax) + "\n")


# ---- source scan of every compiled source, comments and doc strings removed ----
def code_only(s):
    out, i, depth, n = [], 0, 0, len(s)
    while i < n:
        if s.startswith("/-", i): depth += 1; i += 2; continue
        if depth and s.startswith("-/", i): depth -= 1; i += 2; continue
        if depth: out.append("\n" if s[i] == "\n" else " "); i += 1; continue
        if s.startswith("--", i):
            j = s.find("\n", i); j = n if j < 0 else j; out.append(" " * (j - i)); i = j; continue
        if s[i] == '"':
            j = i + 1
            while j < n and s[j] != '"': j += 2 if s[j] == "\\" else 1
            out.append(" " * (j + 1 - i)); i = j + 1; continue
        out.append(s[i]); i += 1
    return "".join(out)


bad = []
for m in record + [ID + "_Cited"]:
    p = index[m][0] if m in index else CITED
    for i, ln in enumerate(code_only(open(p, encoding="utf-8").read()).split("\n"), 1):
        if re.search(r"\b(sorry|admit|native_decide|implemented_by)\b|^\s*(?:private\s+|protected\s+)?(axiom|unsafe)\b", ln):
            bad.append("%s:%d" % (san(p), i))
log.append("# source scan of %d files (sorry / admit / axiom / native_decide / unsafe / implemented_by in code, comments removed): %d %s"
           % (len(record) + 1, len(bad), bad[:5]))
if bad: ok = False

# ---- twins ----
tw = [H, "# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).",
      "# Each control (a kit twin with its mutation undone) must COMPILE."]
twins = [(os.path.join(LEANROOT, "BHS1_A7_MUTATE.lean"), LEANROOT), (os.path.join(LEANROOT, "BHS1_A11_MUTATE.lean"), LEANROOT)]
twins += [(p, os.path.dirname(p)) for p in twin_files]
nt = nc = 0
if ok:
    for p, root in twins:
        name = os.path.basename(p)[:-5]
        rc, dt, rss, txt = run_lean(["-R", root, p])
        errs = [l for l in txt.splitlines() if ": error" in l]
        own = [l for l in errs if name in l and "unknown module" not in l and "object file" not in l]
        good = rc != 0 and bool(own) and not any("object file" in l or "unknown module prefix" in l for l in errs)
        nt += good
        tw.append("twin %s exit %d errors %d -> %s :: %s" % (name, rc, len(errs), "FAILS AS REQUIRED" if good else "DOES NOT FAIL AS REQUIRED",
                                                       san(own[0])[:240] if own else "no error in the twin file"))
    for p in ctrl_files:
        rc, dt, rss, txt = run_lean(["-R", os.path.dirname(p), p])
        good = rc == 0 and ": error" not in txt
        nc += good
        tw.append("control %s exit %d -> %s%s" % (os.path.basename(p)[:-5], rc, "COMPILES AS REQUIRED" if good else "DOES NOT COMPILE",
                                                 "" if good else " :: " + san(txt)[:300]))
    tw.append("# twins failing as required: %d/%d; controls compiling as required: %d/%d" % (nt, len(twins), nc, len(ctrl_files)))
    open(os.path.join(HERE, ID + "_lean_twins.out"), "w").write("\n".join(tw) + "\n")
    log.append(tw[-1])
    if nt != len(twins) or nc != len(ctrl_files) or len(twin_files) < 2 or len(ctrl_files) != len(twin_files): ok = False
log.append("# modules compiled from source: %d of %d; peak resident memory of one lean process %d MB; wall %ds"
           % (nmod, len(record), peak[0], time.time() - t_all))
log.append(ID + " LEAN BUILD OK" if ok else ID + " LEAN BUILD FAILED")
open(os.path.join(HERE, ID + "_lean_build.out"), "w").write("\n".join(san(l) for l in log) + "\n")
print(log[-1]); sys.exit(0 if ok else 1)
