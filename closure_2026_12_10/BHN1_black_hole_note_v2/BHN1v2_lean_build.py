#!/usr/bin/env python3
"""BHN1 version 2: rebuild every Lean declaration the note cites, from zero, at the note's pin.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Adapted from closure_2026_12_11/BHW1_hole_wide_chart/build_bhw1.py.

  nice -n 17 python3 -I -B BHN1v2_lean_build.py <empty work folder outside the repository>

1. Extracts the pin's Lean sources with `git archive <pin>` (the Lean project tree and the lane folders whose Lean
   files the note cites) into <work>/src. Nothing is read from the working tree except this kit's own Lean files
   (BHN1v2_Cited.lean and lean_twins/), whose SHA-256 is logged.
2. Compiles, from source and one Lean process at a time, the import closure of BHN1v2_Cited.lean into <work>/out.
   The record's own lake build folder is OFF the search path: only Mathlib and its dependencies are pre-compiled.
   The Mathlib revision of the pin's lake-manifest.json must equal the one on the search path.
3. Compiles BHN1v2_Cited.lean, which prints the axioms of every cited declaration by its full name.
4. Twins, each must FAIL with an error in the twin file: BHS1_A7_MUTATE.lean and BHS1_A11_MUTATE.lean read from the
   pin, and the kit's lean_twins/*.lean; each kit twin's control (lean_twins/controls/) must compile.
5. Source scan of every compiled source for sorry / admit / axiom / native_decide / unsafe / implemented_by.
Writes BHN1v2_lean_build.out, BHN1v2_lean_axioms.out and BHN1v2_lean_twins.out (paths sanitized) and ends with
"BHN1v2 LEAN BUILD OK" only if every step holds."""
import glob, hashlib, json, os, re, subprocess, sys, tarfile, io, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LEANREL = "fable_independent_2026/lean_2026"
LANES = ["closure_2026_12_11/HIL1_hilbert_variation", "closure_2026_12_11/FEQ1_field_equations",
         "closure_2026_12_11/BHW1_hole_wide_chart", "closure_2026_12_11/GCW1_gravity_certificate_witness",
         "closure_2026_12_11/GCW1_gravity_certificate_witness/gravcert_src",
         "closure_2026_12_10/FPC1_first_principles_chain", "closure_2026_12_10/BHR1_black_hole_relations"]
ARCH = [l for l in LANES if not l.endswith("/gravcert_src")]   # gravcert_src is inside GCW1's folder
PIN = open(os.path.join(HERE, "BHN1v2_pin.txt")).read().split()[0]
WORK = os.path.abspath(sys.argv[1]); SRC = os.path.join(WORK, "src"); OUT = os.path.join(WORK, "out")
STD = "[propext, Classical.choice, Quot.sound]"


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

# ---- module index: the pin's Lean tree (dotted names), then the lane folders (flat names) ----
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
order, seen = [], set()


def visit(m, stack=()):
    if m in seen or m not in index: return
    if m in stack: sys.exit("import cycle at " + m)
    for i in imp_re.findall(open(index[m][0], encoding="utf-8").read()): visit(i, stack + (m,))
    seen.add(m); order.append(m)


visit("BHN1v2_Cited")
record = [m for m in order if m != "BHN1v2_Cited"]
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
H = "# BHN1 version 2. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
log = [H, "# pin: " + PIN, "# toolchain: " + ver + "; pin's lean-toolchain: " + tc_pin,
       "# Mathlib revision: pin's lake-manifest.json " + str(mrev_pin) + "; on the search path " + str(mrev_path),
       "# sources: git archive of the pin into <pin>; kit files BHN1v2_Cited.lean " + sha(os.path.join(HERE, "BHN1v2_Cited.lean")),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
       "# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start",
       "# modules in the import closure of BHN1v2_Cited: %d; names with two different sources: %s" % (len(record), ", ".join(dup) or "none"),
       "# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>"]
ok = mrev_pin == mrev_path and bool(mrev_pin)
if not ok: log.append("MATHLIB REVISION MISMATCH")


def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace(".", os.sep) + ".olean"); os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(["nice", "-n", "10", leanb, "-R", root, "-o", dst, path], env=env, capture_output=True, text=True)
    return r.returncode, time.time() - t0, r.stdout + r.stderr


t_all = time.time()
for m in record if ok else []:
    path, root = index[m]
    rc, dt, txt = compile_mod(m, path, root)
    ne = len(re.findall(r": error", txt)); ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append("%s exit %d %ds errors %d sorry-warnings %d source %s" % (m, rc, dt, ne, ns, san(path)))
    print(log[-1], flush=True)
    if rc != 0 or ns: ok = False; break

ax = []
if ok:
    rc, dt, txt = compile_mod("BHN1v2_Cited", os.path.join(HERE, "BHN1v2_Cited.lean"), HERE)
    ax = [re.sub(r"^.*?: info: ", "", l) for l in txt.splitlines() if "depends on axioms" in l or "does not depend on any axioms" in l]
    cited = re.findall(r"^#print axioms (\S+)$", open(os.path.join(HERE, "BHN1v2_Cited.lean")).read(), re.M)
    std = [l for l in ax if l.endswith("depends on axioms: " + STD)]
    noax = [l for l in ax if "does not depend on any axioms" in l]
    other = [l for l in ax if l not in std and l not in noax]
    errs = [l for l in txt.splitlines() if ": error" in l]
    log.append("BHN1v2_Cited exit %d %ds; cited %d; axiom lines %d: standard %d, none %d, other %d; sorryAx %d; errors %d" %
               (rc, dt, len(cited), len(ax), len(std), len(noax), len(other), txt.count("sorryAx"), len(errs)))
    for e in errs[:10]: log.append("  " + san(e)[:300])
    if rc != 0 or len(ax) != len(cited) or other or "sorryAx" in txt or errs: ok = False
    open(os.path.join(HERE, "BHN1v2_lean_axioms.out"), "w").write(
        H + "\n# pin " + PIN + "; every declaration the note cites, by its full name (BHN1v2_Cited.lean), compiled from zero\n"
        + "# lines %d; standard %s: %d; no axioms: %d; other: %d; sorryAx: %d\n" % (len(ax), STD, len(std), len(noax), len(other), txt.count("sorryAx"))
        + "\n".join(ax) + "\n")

# ---- source scan of every compiled source ----
bad = []
for m in record + ["BHN1v2_Cited"]:
    p = index[m][0] if m in index else os.path.join(HERE, "BHN1v2_Cited.lean")
    for i, ln in enumerate(open(p, encoding="utf-8"), 1):
        code = ln.split("--")[0]
        if re.search(r"\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b", code): bad.append("%s:%d" % (san(p), i))
log.append("# source scan (sorry / admit / axiom / native_decide / unsafe / implemented_by in code lines): %d %s" % (len(bad), bad[:5]))
# block comments and doc strings may carry the words; a hit is listed, read and only then accepted (none expected)
if bad: ok = False

# ---- twins ----
tw = [H, "# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error).",
      "# Each control (a kit twin with its mutation undone) must COMPILE."]
twins = [(os.path.join(LEANROOT, "BHS1_A7_MUTATE.lean"), LEANROOT), (os.path.join(LEANROOT, "BHS1_A11_MUTATE.lean"), LEANROOT)]
twins += [(p, os.path.dirname(p)) for p in sorted(glob.glob(os.path.join(HERE, "lean_twins", "*.lean")))]
ctrls = sorted(glob.glob(os.path.join(HERE, "lean_twins", "controls", "*.lean")))
nt = nc = 0
if ok:
    for p, root in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(["nice", "-n", "10", leanb, "-R", root, p], env=env, capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ": error" in l]
        own = [l for l in errs if name in l and "unknown module" not in l and "object file" not in l]
        good = r.returncode != 0 and bool(own) and not any("object file" in l or "unknown module prefix" in l for l in errs)
        nt += good
        tw.append("twin %s exit %d errors %d -> %s :: %s" % (name, r.returncode, len(errs), "FAILS AS REQUIRED" if good else "DOES NOT FAIL AS REQUIRED",
                                                       san(own[0])[:240] if own else "no error in the twin file"))
    for p in ctrls:
        r = subprocess.run(["nice", "-n", "10", leanb, "-R", os.path.dirname(p), p], env=env, capture_output=True, text=True)
        good = r.returncode == 0 and ": error" not in (r.stdout + r.stderr)
        nc += good
        tw.append("control %s exit %d -> %s" % (os.path.basename(p)[:-5], r.returncode, "COMPILES AS REQUIRED" if good else "DOES NOT COMPILE"))
    tw.append("# twins failing as required: %d/%d; controls compiling as required: %d/%d" % (nt, len(twins), nc, len(ctrls)))
    open(os.path.join(HERE, "BHN1v2_lean_twins.out"), "w").write("\n".join(tw) + "\n")
    log.append(tw[-1])
    if nt != len(twins) or nc != len(ctrls): ok = False
log.append("# wall %ds" % (time.time() - t_all))
log.append("BHN1v2 LEAN BUILD OK" if ok else "BHN1v2 LEAN BUILD FAILED")
open(os.path.join(HERE, "BHN1v2_lean_build.out"), "w").write("\n".join(log) + "\n")
print(log[-1]); sys.exit(0 if ok else 1)
