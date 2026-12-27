#!/usr/bin/env python3
"""DRV1 A24: the checks V0 to V5 of FROZEN_CRITERIA_A24.md on lane GRD1.
    python3 -B drv1_a24_checks.py record    V0, V3   -> drv1_a24_record.out
    python3 -B drv1_a24_checks.py build     V1, V2, V4   -> drv1_a24_build.out, drv1_a24_axioms.out (compiles into an empty folder under TMPDIR, removed at the end)
    python3 -B drv1_a24_checks.py link      V5   -> drv1_a24_link.out
Nothing of the lane is written to. Information only."""
import os, re, subprocess as sp, sys, tempfile, shutil, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
LANE = "closure_2026_12_22/GRD1_grid_goes_to_law"; L = os.path.join(REPO, LANE); LIB = os.path.join(REPO, "fable_independent_2026", "lean_2026")
FROZEN = "d9aa48e0fb"                                        # the lane's criteria and statements, committed before its proofs (origin)
STD = {"propext", "Classical.choice", "Quot.sound"}
out = []


def say(*a):
    s = " ".join(str(x) for x in a); out.append(s); print(s, flush=True)


def save(name):
    open(os.path.join(HERE, name), "w").write("\n".join(out) + "\n")


def git(*a, text=False):
    return sp.run(["git", "-C", REPO, *a], capture_output=True, text=text, check=True).stdout


def code(src):
    """Lean source without its comments and strings."""
    o, i, depth = [], 0, 0
    while i < len(src):
        if src.startswith("/-", i): depth += 1; i += 2
        elif depth and src.startswith("-/", i): depth -= 1; i += 2
        elif depth: i += 1
        elif src.startswith("--", i): i = src.find("\n", i) if "\n" in src[i:] else len(src)
        else: o.append(src[i]); i += 1
    return re.sub(r'"[^"\n]*"', '""', "".join(o))


def modules():
    return sorted(f[:-5] for f in os.listdir(L) if f.endswith(".lean") and f != "GRD1_MUTATE.lean")


def record():
    ok = True; names = git("ls-tree", "-r", "--name-only", "origin/main", "--", LANE, text=True).split()
    bad = [n for n in names if not os.path.exists(os.path.join(REPO, n)) or open(os.path.join(REPO, n), "rb").read() != git("show", "origin/main:" + n)]
    extra = [f for f in sorted(os.listdir(L)) if f"{LANE}/{f}" not in names and not f.startswith(("__", "."))]
    ok &= not bad and not extra; say(f"V0 lane files on origin: {len(names)}; different on disk: {bad or 'none'}; on disk only: {extra or 'none'}")
    same = git("show", f"{FROZEN}:{LANE}/GRD1_Statement.lean") == open(os.path.join(L, "GRD1_Statement.lean"), "rb").read()
    ok &= same; say(f"V0 GRD1_Statement.lean equals the copy committed before the proofs ({FROZEN}): {'yes' if same else 'NO'}")
    lib = [n for n in git("ls-tree", "-r", "--name-only", "origin/main", "--", "fable_independent_2026/lean_2026", text=True).split() if re.search(r"/(DRV1|ELV1|SOB1)/.*\.lean$", n)]
    bad = [n for n in lib if not os.path.exists(os.path.join(REPO, n)) or open(os.path.join(REPO, n), "rb").read() != git("show", "origin/main:" + n)]
    ok &= not bad; say(f"V0 library sources DRV1, ELV1, SOB1 on origin: {len(lib)}; different on disk: {bad or 'none'}")
    need = sorted({m for f in modules() for m in re.findall(r"^import ((?:SOB1|DRV1|ELV1)\S*)", open(os.path.join(L, f + ".lean")).read(), re.M)} | {"SOB1.Link", "SOB1.Flux", "DRV1.Variational"})
    r = sp.run(["lake", "build", "--no-build", *need], cwd=LIB, capture_output=True, text=True)
    ok &= r.returncode == 0; say(f"V0 library modules the checks import ({', '.join(need)}) are built from their present sources: {'yes' if r.returncode == 0 else 'NO: ' + (r.stdout + r.stderr)[-400:]}")
    hits = [(f, w) for f in modules() + ["GRD1_MUTATE"] for w in ("sorry", "admit", "axiom", "native_decide") if re.search(r"\b" + w + r"\b", code(open(os.path.join(L, f + ".lean")).read()))]
    ok &= not hits; say(f"V3 'sorry', 'admit', 'axiom', 'native_decide' in the code of {len(modules()) + 1} lane files: {hits or 'none'}")
    say("RECORD:", "PASS" if ok else "FAIL"); save("drv1_a24_record.out"); return ok


def build():
    path = sp.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=LIB, capture_output=True, text=True, check=True).stdout.strip()
    lean = sp.run(["lake", "env", "which", "lean"], cwd=LIB, capture_output=True, text=True, check=True).stdout.strip()
    top = tempfile.mkdtemp(prefix="drv1_a24_"); env = dict(os.environ, LEAN_PATH=f"{top}:{path}", LEAN_NUM_THREADS="2"); t0 = time.time(); peak = []
    def one(src, olean):
        c = ["/usr/bin/time", "-l", "nice", "-n", "10", lean, "-R", os.path.dirname(src)] + (["-o", olean] if olean else []) + [src]
        r = sp.run(c, cwd=LIB, env=env, capture_output=True, text=True); m = re.search(r"(\d+)\s+maximum resident set size", r.stderr); peak.append(int(m.group(1)) / 1e9 if m else 0)
        return r.returncode, (r.stdout + r.stderr[: m.start()] if m else r.stdout + r.stderr).replace(REPO + "/", "")
    mods = modules(); deps = {m: re.findall(r"^import (GRD1_\w+)", open(os.path.join(L, m + ".lean")).read(), re.M) for m in mods}; done, res = set(), {}
    try:
        with ThreadPoolExecutor(2) as ex:
            run = {}
            while len(done) < len(mods):
                for m in mods:
                    if m not in done and m not in run and all(d in done for d in deps[m]): run[m] = ex.submit(one, os.path.join(L, m + ".lean"), os.path.join(top, m + ".olean"))
                if not run: break                            # nothing running and nothing that could start: a circle in the imports
                for m, f in list(run.items()):
                    if f.done(): res[m] = f.result(); done.add(m); del run[m]
                time.sleep(0.2)
        good = [m for m in mods if m in res and res[m][0] == 0 and not re.search(r"\berror\b", res[m][1])]
        v1 = len(good) == len(mods) == 39; say(f"V1 modules compiled from source into an empty folder: {len(good)} of {len(mods)} accepted; not accepted: {[m for m in mods if m not in good] or 'none'}")
        rc, txt = one(os.path.join(HERE, "drv1_a24_axioms.lean"), None); open(os.path.join(HERE, "drv1_a24_axioms.out"), "w").write(txt)
        want = re.findall(r"^#print axioms (\S+)", open(os.path.join(HERE, "drv1_a24_axioms.lean")).read(), re.M); flat = re.sub(r"\s+", " ", txt)
        got = {n: {a.strip() for a in ax.split(",")} for n, ax in re.findall(r"'(\S+)' depends on axioms: \[([^\]]*)\]", flat)}
        odd = [n for n in want if n not in got or not got[n] <= STD]; v2 = rc == 0 and not odd and not re.search(r"\berror\b|sorry", txt)
        say(f"V2 declarations asked: {len(want)}; within Lean's three axioms: {len(want) - len(odd)}; other or missing: {odd or 'none'}; DRV1's own file exit {rc}")
        rc, txt = one(os.path.join(L, "GRD1_MUTATE.lean"), None); n, e = len(re.findall("error: Type mismatch", txt)), len(re.findall(r"\berror\b", txt)); v4 = rc != 0 and n == e == 5
        say(f"V4 GRD1_MUTATE.lean: exit {rc}, {e} errors, {n} of them type mismatches (refused as it must be: {'yes' if v4 else 'NO'})")
    finally:
        shutil.rmtree(top)
    say(f"largest single process {max(peak):.2f} GB, two at a time"); print(f"{time.time() - t0:.0f} s"); say("BUILD:", "PASS" if v1 and v2 and v4 else "FAIL"); save("drv1_a24_build.out"); return v1 and v2 and v4


def link():
    ok = True
    def one(a): return sp.run(["nice", "-n", "10", sys.executable, "-B", os.path.join(L, "grd1_code.py"), *a], cwd=REPO, capture_output=True, text=True)
    jobs = [["sparc"], ["hud0"], ["hud1"], ["hud2"], ["rest"], ["rest", "M1"]]
    with ThreadPoolExecutor(3) as ex: rs = list(ex.map(one, jobs))
    grids = 0
    for a, r in zip(jobs, rs):
        t = (r.stdout.strip() or r.stderr[-300:]).replace(REPO + "/", ""); say("V5", t); m = re.search(r": (\d+) grids, (\d+) differ", t); p = "line 1e-12: PASS" in t
        if len(a) == 1: ok &= bool(m) and m.group(2) == "0" and p; grids += int(m.group(1)) if m else 0
        else: ok &= "line 1e-12: FAIL" in t
    ok &= grids == 473; say(f"V5 grids together: {grids} (473 expected); the altered twin must miss the line")
    say("LINK:", "PASS" if ok else "FAIL"); save("drv1_a24_link.out"); return ok


if __name__ == "__main__":
    sys.exit(0 if {"record": record, "build": build, "link": link}[sys.argv[1]]() else 1)
