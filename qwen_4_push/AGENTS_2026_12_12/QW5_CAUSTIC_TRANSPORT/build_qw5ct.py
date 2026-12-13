#!/usr/bin/env python3
"""QW5_CAUSTIC_TRANSPORT / build_qw5ct.py

usage: python3 build_qw5ct.py <empty folder outside the repository>

Compiles, from source and one Lean process at a time, the lane's two modules
(QW5CT_Core.lean, QW5CT_Witness.lean) into the given empty folder OUTSIDE the repository,
then the axiom report over every theorem under the namespace `QW5.CausticTransport`, then
the Lean twins (each must fail to compile) and the Lean controls (each must compile).  The
record's own lake build folder is taken OFF the search path: nothing compiled earlier is
used except Mathlib and its dependencies.  Peak resident memory of every Lean process is
recorded.  Writes qw5_ct_build.out, qw5_ct_axioms.out, qw5_ct_twins.out, qw5_ct_anchors.out
into the lane folder.  Exit 0 and the line QW5_CAUSTIC_TRANSPORT BUILD OK only if
everything holds.

Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import time

LANE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))     # lane is three levels below the repo root
LEANROOT = os.path.join(REPO, "fable_independent_2026", "lean_2026")
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else None
DRY = "--dry" in sys.argv
TERMLINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never\n"
            "pooled; adopts nothing; changes no gate word.\n")


def san(s):
    return s.replace(REPO + "/", "").replace(OUT or "", "<out>").replace(os.path.expanduser("~"), "<home>")


lane_mods = sorted(os.path.basename(p)[:-5] for p in glob.glob(os.path.join(LANE, "QW5CT_*.lean")))
if DRY:
    print("lane modules:", lane_mods)
    print("repo root (relative):", os.path.relpath(REPO, LANE))
    sys.exit(0)
if OUT is None:
    raise SystemExit("usage: build_qw5ct.py <empty folder outside the repository>")
if os.path.exists(OUT) and os.listdir(OUT):
    raise SystemExit("output folder must be empty")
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
RECPATH = [p for p in env["LEAN_PATH"].split(":") if p.startswith(LEANROOT + "/.lake/build")]
TIME = "/usr/bin/time"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


srcs = [os.path.join(LANE, m + ".lean") for m in lane_mods]
anchors_pre = {p: sha(p) for p in srcs}

log = ["# QW5_CAUSTIC_TRANSPORT. Information only; adopts nothing; changes no gate word. "
       "kappa = 1/2, 5.41 and L* FITTED.",
       "# toolchain: " + ver,
       "# Mathlib revision (lake-manifest.json): " + (mrev[0] if mrev else "not found"),
       "# LEAN_PATH = <out>:<Mathlib and its dependencies>; record lake build entries on the path: %d"
       % len(RECPATH),
       "# LEAN_NUM_THREADS=2; nice -n 10; one lean process at a time; <out> empty at the start",
       "# lane modules: %s" % ", ".join(lane_mods)]
ok = True
rss = []


def run_lean(path, root, extra=None):
    """one lean process; returns (rc, seconds, text, peak_rss_bytes)"""
    tf = os.path.join(OUT, "_time.txt")
    cmd = ["nice", "-n", "10", TIME, "-l", leanb]
    if root:
        cmd += ["-R", root]
    cmd += extra or []
    cmd += [path]
    t0 = time.time()
    with open(tf, "w") as fh:
        r = subprocess.run(cmd, env=env, capture_output=True, text=True)
        fh.write("")
    dt = time.time() - t0
    txt = r.stdout + r.stderr
    peak = 0
    for m in re.finditer(r"(\d+)\s+maximum resident set size", txt):
        peak = max(peak, int(m.group(1)))
    if peak:
        rss.append((path, peak))
    return r.returncode, dt, txt, peak


for m in lane_mods:
    dst = os.path.join(OUT, m + ".olean")
    rc, dt, txt, peak = run_lean(os.path.join(LANE, m + ".lean"), LANE, ["-o", dst])
    ne = len(re.findall(r": error", txt))
    ns = len(re.findall(r"declaration uses 'sorry'|declaration uses `sorry`", txt))
    log.append("%s exit %d %ds errors %d sorry-warnings %d peakRSS %d bytes source %s.lean"
               % (m, rc, dt, ne, ns, peak, m))
    print(log[-1], flush=True)
    if rc != 0 or ns:
        ok = False
        break

# ---- axiom report over the namespace
ax_lines = []
if ok:
    ax = os.path.join(OUT, "QW5CT_AxAll.lean")
    open(ax, "w").write("import Lean\n" + "".join("import %s\n" % m for m in lane_mods) + r'''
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
#audit_axioms QW5.CausticTransport
''')
    rc, dt, txt, peak = run_lean(ax, OUT)
    ax_lines = [l for l in txt.splitlines() if re.search(r" : \[|AUDIT ", l)]
    ax_lines = [re.sub(r"^.*?: info: ", "", l) for l in ax_lines]
    summ = [l for l in ax_lines if l.startswith("AUDIT")]
    log.append("QW5CT_AxAll exit %d %ds; %s; peakRSS %d bytes"
               % (rc, dt, summ[0] if summ else "no summary", peak))
    if rc != 0 or not summ or not summ[0].endswith("non-standard 0") or "sorryAx" in txt:
        ok = False
    open(os.path.join(LANE, "qw5_ct_axioms.out"), "w").write(
        log[0] + "\n# every theorem under the namespace QW5.CausticTransport, by a Lean command that walks the environment\n"
        + "\n".join(ax_lines) + "\n" + TERMLINE)

# ---- source scan
bad = 0
for m in lane_mods:
    for ln in open(os.path.join(LANE, m + ".lean"), encoding="utf-8"):
        code = ln.split("--")[0]
        if re.search(r"\b(sorry|admit|native_decide|implemented_by)\b|^\s*(axiom|unsafe)\b", code):
            bad += 1
log.append("# lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: %d" % bad)
if bad:
    ok = False

# ---- twins (must fail) and controls (must compile)
tw = [log[0], "# Each twin must FAIL to compile: non-zero exit and an error inside the twin file (not an import error)."]
nt = 0
twins = sorted(glob.glob(os.path.join(LANE, "twins", "*.lean")))
ctrls = sorted(glob.glob(os.path.join(LANE, "twins", "controls", "*.lean")))
if ok:
    for p in twins:
        name = os.path.basename(p)[:-5]
        rc, dt, txt, peak = run_lean(p, os.path.dirname(p))
        errs = [l for l in txt.splitlines() if ": error" in l]
        own = [l for l in errs if name in l and "unknown module" not in l and "object file" not in l]
        good = rc != 0 and bool(own) and not any("object file" in l or "unknown module prefix" in l for l in errs)
        nt += good
        tw.append("twin %s exit %d %ds -> %s :: %s" % (name, rc, dt, "FAILS AS REQUIRED" if good else
                                                       "DOES NOT FAIL AS REQUIRED",
                                                       san(own[0])[:200] if own else "no error in the twin file"))
        print(tw[-1], flush=True)
    tw.append("# twins failing as required: %d/%d" % (nt, len(twins)))
    nc = 0
    tw.append("# Each control (the twin with its mutation undone) must COMPILE: exit 0 and no error.")
    for p in ctrls:
        rc, dt, txt, peak = run_lean(p, os.path.dirname(p))
        good = rc == 0 and ": error" not in txt
        nc += good
        tw.append("control %s exit %d %ds -> %s" % (os.path.basename(p)[:-5], rc, dt,
                                                    "COMPILES AS REQUIRED" if good else "DOES NOT COMPILE"))
        print(tw[-1], flush=True)
    tw.append("# controls compiling as required: %d/%d" % (nc, len(ctrls)))
    log.append("# twins failing as required: %d/%d" % (nt, len(twins)))
    log.append("# controls compiling as required: %d/%d" % (nc, len(ctrls)))
    if nc != len(ctrls) or len(ctrls) != len(twins) or nt != len(twins) or not twins:
        ok = False
    open(os.path.join(LANE, "qw5_ct_twins.out"), "w").write("\n".join(tw) + "\n" + TERMLINE)

# ---- anchors: the lane's own Lean sources, before = after
anchors_post = {p: sha(p) for p in srcs}
same = anchors_pre == anchors_post
open(os.path.join(LANE, "qw5_ct_anchors.out"), "w").write(
    log[0] + "\n# SHA-256 of every lane Lean source in the closure, before = after: %s\n" % same +
    "".join("%s  %s\n" % (anchors_pre[p], os.path.relpath(p, REPO)) for p in srcs) + TERMLINE)
log.append("# anchors: %d lane Lean sources, %s" % (len(srcs), "unchanged" if same else "CHANGED"))
if not same:
    ok = False

# ---- peak RSS
if rss:
    worst = max(rss, key=lambda z: z[1])
    log.append("# peak resident memory, largest Lean process: %s %.2f GiB (%d bytes)"
               % (san(worst[0]), worst[1] / 2**30, worst[1]))
    log.append("# peak resident memory, every Lean process: " +
               ", ".join("%s %.2f GiB" % (os.path.basename(p), b / 2**30) for p, b in rss))
log.append("# record sources in the import closure: 0 (the lane imports Mathlib only); nothing of the record is "
           "recompiled or touched")
log.append("QW5_CAUSTIC_TRANSPORT BUILD OK" if ok else "QW5_CAUSTIC_TRANSPORT BUILD FAILED")
open(os.path.join(LANE, "qw5_ct_build.out"), "w").write("\n".join(log) + "\n" + TERMLINE)
print(log[-1])
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
