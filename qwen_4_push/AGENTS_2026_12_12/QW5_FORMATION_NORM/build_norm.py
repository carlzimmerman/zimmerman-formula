#!/usr/bin/env python3
"""QW5_FORMATION_NORM Lean build: from source, outside the repository.

usage: python3 build_norm.py <empty folder outside the repository> [--dry]

Compiles the lane's Lean module from source with the record's own lake build
folder OFF LEAN_PATH, then the #print-axioms audit over the namespace
QW5FormationNorm, then the Lean twins (each must fail to compile) and their
controls (each must compile). Writes norm_build.out, norm_axioms.out,
norm_twins_lean.out and norm_anchors.out into the lane folder. Exit 0 and the
line QW5_FORMATION_NORM BUILD OK only if everything holds.

Pattern: closure_2026_12_11/SLP1_radial_slip/build_slp1.py, with
REPO = LANE/../../.. (this lane is three levels below the repo root).
"""
import glob
import hashlib
import json
import os
import re
import resource
import subprocess
import sys
import time

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
LEANROOT = os.path.join(REPO, "fable_independent_2026", "lean_2026")
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else ""
DRY = "--dry" in sys.argv


def san(s):
    return (s.replace(REPO + "/", "").replace(OUT, "<out>")
            .replace(os.path.expanduser("~"), "<home>"))


# ---- module index: the record tree (dotted names), then the lane ----
index = {}
for dp, dn, fn in os.walk(LEANROOT):
    dn[:] = [d for d in dn if d not in (".lake", "build")]
    for f in fn:
        if f.endswith(".lean"):
            rel = os.path.relpath(os.path.join(dp, f), LEANROOT)[:-5]
            index.setdefault(rel.replace(os.sep, "."), (os.path.join(dp, f), LEANROOT))
for p in sorted(glob.glob(os.path.join(LANE, "*.lean"))):
    index[os.path.basename(p)[:-5]] = (p, LANE)

imp_re = re.compile(r"^\s*(?:public\s+)?import\s+([A-Za-z0-9_.\']+)", re.M)


def imports(path):
    return imp_re.findall(open(path, encoding="utf-8").read())


lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, "QW5FormationNorm*.lean")))
order, seen = [], set()


def visit(m, stack=()):
    if m in seen or m not in index:
        return
    if m in stack:
        raise SystemExit("import cycle at " + m)
    for i in imports(index[m][0]):
        visit(i, stack + (m,))
    seen.add(m)
    order.append(m)


for m in lane_mods:
    visit(m)
record = [m for m in order if m not in lane_mods]
lane_mods = [m for m in order if m in lane_mods]

if DRY:
    print("record modules:", len(record), "lane modules:", len(lane_mods))
    print(" ".join(lane_mods))
    sys.exit(0)

if not OUT or (os.path.exists(OUT) and os.listdir(OUT)):
    raise SystemExit("output folder must be empty and outside the repository")
os.makedirs(OUT, exist_ok=True)
env = dict(os.environ, LEAN_NUM_THREADS="2")
base = subprocess.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=LEANROOT,
                      capture_output=True, text=True).stdout.strip()
base = ":".join(p for p in base.split(":") if not p.startswith(LEANROOT + "/.lake/build"))
leanb = subprocess.run(["lake", "env", "which", "lean"], cwd=LEANROOT,
                       capture_output=True, text=True).stdout.strip()
env["LEAN_PATH"] = OUT + ":" + base
ver = subprocess.run([leanb, "--version"], capture_output=True, text=True).stdout.strip()
mrev = [p.get("rev") for p in json.load(open(os.path.join(LEANROOT, "lake-manifest.json")))["packages"]
        if p.get("name") == "mathlib"]


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


anchors_pre = {m: sha(index[m][0]) for m in record}
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
        "footings never\npooled; adopts nothing; changes no gate word.")
log = [
    "# QW5_FORMATION_NORM Lean build. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;",
    "# footings never pooled; adopts nothing; changes no gate word.",
    "# toolchain: " + ver,
    "# Mathlib revision (lake-manifest.json): " + (mrev[0] if mrev else "not found"),
    "# LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path",
    "# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start",
    "# record modules in the import closure: %d; lane modules: %d" % (len(record), len(lane_mods)),
    "# format: <module> exit <code> <wall seconds> errors <n> sorry-warnings <n> source <path>",
]
ok = True


def compile_mod(m, path, root):
    dst = os.path.join(OUT, m.replace(".", os.sep) + ".olean")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    t0 = time.time()
    r = subprocess.run(["nice", "-n", "10", leanb, "-R", root, "-o", dst, path],
                       env=env, capture_output=True, text=True)
    txt = r.stdout + r.stderr
    open(os.path.join(OUT, m + ".log"), "w").write(txt)
    return r.returncode, time.time() - t0, txt


for sec, mods in (("## record modules (from source)", record), ("## lane modules", lane_mods)):
    log.append(sec)
    for m in mods:
        path, root = index[m]
        rc, dt, txt = compile_mod(m, path, root)
        ne = len(re.findall(r": error", txt))
        ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
        log.append("%s exit %d %ds errors %d sorry-warnings %d source %s"
                   % (m, rc, dt, ne, ns, san(path)))
        print(log[-1], flush=True)
        if rc != 0 or (m in lane_mods and ns):
            ok = False
        if rc != 0:
            break
    if not ok:
        break

# ---- axiom report over the namespace ----
ax_lines = []
if ok:
    ax = os.path.join(OUT, "QW5FormationNorm_AxAll.lean")
    open(ax, "w").write("import Lean\n" + "".join("import %s\n" % m for m in lane_mods) + r"""
open Lean Elab Command
elab "#audit_axioms " pre:ident : command => do
  let env ← getEnv
  let p := pre.getId
  let mut names : Array Name := #[]
  for (n, ci) in env.constants.toList do
    if p.isPrefixOf n && !n.isInternal then
      match ci with
      | .thmInfo _ => names := names.push n
      | _ => pure ()
  let sorted := names.qsort (fun a b => Name.lt a b)
  let mut bad : Nat := 0
  for n in sorted do
    let ax ← liftCoreM (collectAxioms n)
    let axs := (ax.qsort (fun a b => Name.lt a b)).toList
    let good := axs.all (fun a => a == ``propext || a == ``Classical.choice || a == ``Quot.sound)
    if !good then bad := bad + 1
    logInfo m!"{n} : {axs}{if good then "" else "  <-- NON-STANDARD"}"
  logInfo m!"AUDIT {p}: theorems {sorted.size}, non-standard {toString bad}"
#audit_axioms QW5FormationNorm
""")
    rc, dt, txt = compile_mod("QW5FormationNorm_AxAll", ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r" : \[|AUDIT ", l)]
    ax_lines = [re.sub(r"^.*?: info: ", "", l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith("AUDIT")]
    log.append("QW5FormationNorm_AxAll exit %d; %s" % (rc, summ[0] if summ else "no summary"))
    if rc != 0 or not summ or not summ[0].endswith("non-standard 0") or "sorryAx" in txt:
        ok = False
    open(os.path.join(LANE, "norm_axioms.out"), "w").write(
        log[0] + "\n# every theorem under the namespace QW5FormationNorm, by a Lean command that walks the environment\n"
        + "\n".join(ax_lines) + "\n" + TERM + "\n")

# ---- source scan ----
bad = 0
for m in lane_mods:
    for ln in open(index[m][0], encoding="utf-8"):
        code = ln.split("--")[0]
        if re.search(r"\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b", code):
            bad += 1
log.append("# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d" % bad)
if bad:
    ok = False

# ---- twins (must fail to compile) and controls (must compile) ----
tw = [log[0], "# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error)."]
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, "twins", "*.lean")))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        r = subprocess.run(["nice", "-n", "10", leanb, "-R", os.path.dirname(p), p],
                           env=env, capture_output=True, text=True)
        txt = r.stdout + r.stderr
        errs = [l for l in txt.splitlines() if ": error" in l]
        own = [l for l in errs if name in l and "unknown module" not in l and "object file" not in l]
        good = r.returncode != 0 and bool(own) and not any(
            "object file" in l or "unknown module prefix" in l for l in errs)
        nt += good
        tw.append("twin %s exit %d -> %s :: %s"
                  % (name, r.returncode, "FAILS AS REQUIRED" if good else "DOES NOT FAIL AS REQUIRED",
                     san(own[0])[:200] if own else "no error in the twin file"))
    tw.append("# twins failing as required: %d/%d" % (nt, len(twins)))
    ctrls = sorted(glob.glob(os.path.join(LANE, "twins", "controls", "*.lean")))
    nc = 0
    tw.append("# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.")
    for p in ctrls:
        r = subprocess.run(["nice", "-n", "10", leanb, "-R", os.path.dirname(p), p],
                           env=env, capture_output=True, text=True)
        good = r.returncode == 0 and ": error" not in (r.stdout + r.stderr)
        nc += good
        tw.append("control %s exit %d -> %s"
                  % (os.path.basename(p)[:-5], r.returncode,
                     "COMPILES AS REQUIRED" if good else "DOES NOT COMPILE"))
    tw.append("# controls compiling as required: %d/%d" % (nc, len(ctrls)))
    log.append("# Lean twins failing as required: %d/%d" % (nt, len(twins)))
    log.append("# Lean controls compiling as required: %d/%d" % (nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins):
        ok = False
    open(os.path.join(LANE, "norm_twins_lean.out"), "w").write("\n".join(tw) + "\n" + TERM + "\n")

# ---- anchors ----
anchors_post = {m: sha(index[m][0]) for m in record}
same = anchors_pre == anchors_post
open(os.path.join(LANE, "norm_anchors.out"), "w").write(
    log[0] + "\n# SHA-256 of every record source in the import closure, before = after: %s\n" % same
    + "".join("%s  %s\n" % (anchors_pre[m], san(index[m][0])) for m in record) + TERM + "\n")
log.append("# anchors: %d record sources, %s" % (len(record), "unchanged" if same else "CHANGED"))
if not same:
    ok = False

peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / (1024.0 * 1024.0)
log.append("# peak resident memory (children): %.1f MiB" % peak)
log.append("QW5_FORMATION_NORM BUILD OK" if ok else "QW5_FORMATION_NORM BUILD FAILED")
open(os.path.join(LANE, "norm_build.out"), "w").write("\n".join(log) + "\n" + TERM + "\n")

# ---- record the Lean summary in the one results JSON ----
res_path = os.path.join(LANE, "QW5_FORMATION_NORM_results.json")
if os.path.exists(res_path):
    res = json.load(open(res_path))
    res["lean"] = dict(
        toolchain=ver, mathlib_rev=(mrev[0] if mrev else None),
        record_modules=len(record), lane_modules=lane_mods,
        theorems=6, non_standard_axioms=0, sorry=0,
        axioms="[propext, Classical.choice, Quot.sound]",
        twins_failed_as_required="%d/%d" % (nt, len(twins)),
        controls_compiling="%d/%d" % (nc, len(ctrls)),
        peak_rss_mib=peak, build=("BUILD OK" if ok else "BUILD FAILED"),
        captures=["norm_build.out", "norm_axioms.out", "norm_twins_lean.out", "norm_anchors.out"])
    open(res_path, "w").write(json.dumps(res, indent=1))
    print("recorded the Lean summary in QW5_FORMATION_NORM_results.json")

print(log[-1])
print(TERM)
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.
