#!/usr/bin/env python3
"""DRV1 A26: the checks V0 to V6 of FROZEN_CRITERIA_A26.md and FROZEN_CRITERIA_A26B.md on lane OPR2, on everything it stands on, and on A26's own join.
    python3 -B drv1_a26_checks.py record    V0, V3           -> drv1_a26_record.out
    python3 -B drv1_a26_checks.py build     V1               -> drv1_a26_build.out (every module of the lanes, from source, into an empty folder)
    python3 -B drv1_a26_checks.py prove     V2, V4, V5       -> drv1_a26_prove.out, drv1_a26_axioms.out (A26's own files on top of that folder; it is removed when all pass)
    python3 -B drv1_a26_checks.py use       V6               -> drv1_a26_use.out
The project's own build folder is kept off Lean's search path; only Mathlib is used as built. Nothing of the lanes is
written to. Information only."""
import hashlib, json, os, re, subprocess as sp, sys, shutil, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); LIBD = "fable_independent_2026/lean_2026"; LIB = os.path.join(REPO, LIBD)
ME = "closure_2026_12_10/DRV1_derivation_spine"; OPR = "closure_2026_12_22/OPR2_black_hole_row"; C11 = "closure_2026_12_11/"; C10 = "closure_2026_12_10/"
LANES = [OPR, C11 + "HIL1_hilbert_variation", C11 + "FEQ1_field_equations", C11 + "BHW1_hole_wide_chart"]
ROOTS = [LIBD, *LANES, C11 + "GCW1_gravity_certificate_witness", C11 + "GCW1_gravity_certificate_witness/gravcert_src", C10 + "FPC1_first_principles_chain", C10 + "BHR1_black_hole_relations"]
TOP = ["OPR2_Main", "OPR2_Clock", "HIL1_Vacuity", "BHS1.H.Bifurcation"]; OWN = ["drv1_a26_statement", "drv1_a26_geometry", "drv1_a26_join", "drv1_a26b_statement", "drv1_a26b_geometry", "drv1_a26b_join", "drv1_a26_reader"]
BUILT = os.path.expanduser("~/.cache/drv1_a26_build")                          # the empty folder that `build` fills and `prove` uses
OPR2_CRITERIA = "50837e8a2b"; A26_CRITERIA = {"drv1_a26_statement": "e09675f3a6", "drv1_a26b_statement": "79bb283797"}   # origin commits that came before the proofs
READY = "Spine Health PPN Disc Perturb PNDerive Scalar G8bChain".split()    # the DRV1 modules that OPR2 took ready-made
STD = {"propext", "Classical.choice", "Quot.sound"}; out = []


def say(*a):
    s = " ".join(str(x) for x in a); out.append(s); print(s, flush=True)


def save(name):
    open(os.path.join(HERE, name), "w").write("\n".join(out) + "\n")


def git(*a, text=False):
    return sp.run(["git", "-C", REPO, *a], capture_output=True, text=text, check=True).stdout


def rd(p):
    return open(os.path.join(REPO, p), encoding="utf-8").read()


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


def find(m):
    for r in ROOTS:
        p = f"{r}/{m.replace('.', '/')}.lean"
        if os.path.exists(os.path.join(REPO, p)): return p, r


def modules():
    """every module of the repository on the import list of OPR2's capstone: name -> (file, root, imports)"""
    m = {}
    def visit(n):
        if n in m or not find(n): return
        p, r = find(n); imp = [i for i in re.findall(r"^\s*(?:public\s+)?import\s+(\S+)", rd(p), re.M) if find(i)]; m[n] = (p, r, imp)
        for i in imp: visit(i)
    for n in TOP: visit(n)
    return m


def same(names):
    """names whose bytes on disk are not those of origin/main (one call of git for all of them)"""
    want = {n: h for h, n in (re.match(r"\S+ blob (\S+)\t(.*)", x).groups() for x in git("ls-tree", "-r", "origin/main", "--", *names, text=True).splitlines())}
    have = [n for n in names if os.path.exists(os.path.join(REPO, n))]
    got = dict(zip(have, sp.run(["git", "-C", REPO, "hash-object", "--stdin-paths"], input="\n".join(have), capture_output=True, text=True, check=True).stdout.split()))
    return [n for n in names if n not in want or got.get(n) != want[n]]


def record():
    ok = True
    for l in LANES:
        names = git("ls-tree", "-r", "--name-only", "origin/main", "--", l, text=True).split(); bad = same(names); ok &= not bad
        say(f"V0 {l.split('/')[1]}: {len(names)} files on origin; different on disk: {bad or 'none'}")
    mods = modules(); files = [p for p, _, _ in mods.values()]; bad = same(files); ok &= not bad
    say(f"V0 modules on the import list of OPR2's capstone, HIL1_Vacuity and BHS1.H.Bifurcation added: {len(files)}; different from origin: {bad or 'none'}")
    st = rd(f"{OPR}/OPR2_Statement.lean").strip(); crit = git("show", f"{OPR2_CRITERIA}:{OPR}/FROZEN_CRITERIA.md").decode(); blocks = [b.strip() for b in re.findall(r"```lean\n(.*?)```", crit, re.S)]
    s = st in blocks; ok &= s; say(f"V0 OPR2_Statement.lean equals the Lean text printed in OPR2's criteria ({OPR2_CRITERIA}, before its proofs): {'yes' if s else 'NO'}")
    for m, c in A26_CRITERIA.items():
        f = f"{ME}/{m}.lean"; s = git("show", f"{c}:{f}") == open(os.path.join(REPO, f), "rb").read(); ok &= s
        say(f"V0 {m}.lean equals the copy committed before the proofs ({c}): {'yes' if s else 'NO'}")
    src = files + [f"{ME}/{m}.lean" for m in OWN + ["drv1_a26_axioms", "drv1_a26_mutate"]] + [f"{OPR}/twins/{t}" for t in twins()] + [f"{OPR}/twins/controls/{t}" for t in controls()]
    hits = [(f.split("/")[-1], w) for f in src for w in ("sorry", "admit", "axiom", "native_decide") if re.search(r"\b" + w + r"\b", re.sub(r"#print axioms", "", code(rd(f))))]
    ok &= not hits; say(f"V3 'sorry', 'admit', 'axiom', 'native_decide' in the code of {len(src)} files: {hits or 'none'}")
    say("RECORD:", "PASS" if ok else "FAIL"); save("drv1_a26_record.out"); return ok


def twins():
    return sorted(f for f in os.listdir(os.path.join(REPO, OPR, "twins")) if f.endswith(".lean"))


def controls():
    return sorted(f for f in os.listdir(os.path.join(REPO, OPR, "twins", "controls")) if f.endswith(".lean"))


def lean_env():
    path = sp.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=LIB, capture_output=True, text=True, check=True).stdout.strip()
    path = ":".join(p for p in path.split(":") if not p.startswith(LIB + "/.lake/build"))
    lean = sp.run(["lake", "env", "which", "lean"], cwd=LIB, capture_output=True, text=True, check=True).stdout.strip()
    return lean, dict(os.environ, LEAN_PATH=f"{BUILT}:{path}", LEAN_NUM_THREADS="2")


PEAK = [0]


def one(lean, env, p, r, m=None):
    """compile one file; with m, write its olean into the folder. -> exit code, what Lean printed"""
    o = os.path.join(BUILT, m.replace(".", "/") + ".olean") if m else None
    if o: os.makedirs(os.path.dirname(o), exist_ok=True)
    c = ["/usr/bin/time", "-l", "nice", "-n", "10", lean, "-R", os.path.join(REPO, r)] + (["-o", o] if o else []) + [os.path.join(REPO, p)]
    x = sp.run(c, cwd=LIB, env=env, capture_output=True, text=True); s = re.search(r"(^|\n)\s+[\d.]+ real.*", x.stderr, re.S); k = re.search(r"(\d+)\s+maximum resident set size", x.stderr)
    PEAK.append(int(k.group(1)) / 1e9 if k else 0); return x.returncode, (x.stdout + (x.stderr[: s.start()] if s else x.stderr)).replace(REPO + "/", "")


def compile_all(mods, jobs):
    """compile modules in the order of their imports, `jobs` at a time -> module: (exit code, output)"""
    lean, env = lean_env(); res, run, t0 = {}, {}, time.time()
    with ThreadPoolExecutor(jobs) as ex:
        while len(res) < len(mods):
            for m in mods:
                if m not in res and m not in run and len(run) < jobs and all(i in res or i not in mods for i in mods[m][2]): run[m] = ex.submit(one, lean, env, mods[m][0], mods[m][1], m)
            if not run: break                                # nothing running and nothing that could start: a circle in the imports
            for m, f in list(run.items()):
                if f.done(): res[m] = f.result(); del run[m]; print(f"{time.time() - t0:6.0f} s {m} exit {res[m][0]}", flush=True)
            time.sleep(0.2)
    return res


def fine(r):
    return r is not None and r[0] == 0 and not re.search(r"\berror\b", r[1])


def sums(mods):
    return {m: hashlib.sha256(open(os.path.join(REPO, mods[m][0]), "rb").read()).hexdigest() for m in mods}


def build(jobs=4):
    shutil.rmtree(BUILT, ignore_errors=True); os.makedirs(BUILT); mods = modules(); before = sums(mods); res = compile_all(mods, jobs); good = [m for m in mods if fine(res.get(m))]
    ok = len(good) == len(mods) and sums(mods) == before
    say(f"V1 modules compiled from source into an empty folder (OPR2's import list, HIL1_Vacuity, BHS1.H.Bifurcation): {len(good)} of {len(mods)} accepted; not accepted: {[m for m in mods if m not in good] or 'none'}")
    r8 = [m for m in READY if "DRV1." + m in good]; ok &= len(r8) == 8; say(f"V1 of the eight DRV1 modules that OPR2 took ready-made: {len(r8)} compiled here")
    say(f"V1 no source changed while it ran: {'yes' if sums(mods) == before else 'NO'}; largest single process {max(PEAK):.2f} GB, at most {jobs} at a time")
    json.dump(before, open(os.path.join(BUILT, "sources.json"), "w")); say("BUILD:", "PASS" if ok else "FAIL"); save("drv1_a26_build.out"); return ok


def prove(jobs=4):
    lane = modules(); stamp = json.load(open(os.path.join(BUILT, "sources.json"))); v0 = stamp == sums(lane); say(f"the folder of V1 belongs to today's sources, all {len(stamp)} of them: {'yes' if v0 else 'NO'}")
    own = {m: (f"{ME}/{m}.lean", ME, [i for i in re.findall(r"^import (\S+)", rd(f"{ME}/{m}.lean"), re.M) if i in OWN]) for m in OWN}
    res = compile_all(own, jobs); v5 = all(fine(res.get(m)) for m in OWN)
    say(f"V5, V7 A26's statements, geometry and joins (both freezes) and the reader's own file accepted: {'yes' if v5 else 'NO: ' + str([m for m in OWN if not fine(res.get(m))])}")
    lean, env = lean_env(); T, K = twins(), controls()
    with ThreadPoolExecutor(jobs) as ex:
        go = lambda p, r: ex.submit(one, lean, env, p, r)
        fx, fm = go(f"{ME}/drv1_a26_axioms.lean", ME), go(f"{ME}/drv1_a26_mutate.lean", ME)
        ft, fk = {t: go(f"{OPR}/twins/{t}", f"{OPR}/twins") for t in T}, {t: go(f"{OPR}/twins/controls/{t}", f"{OPR}/twins/controls") for t in K}
    rc, txt = fx.result(); open(os.path.join(HERE, "drv1_a26_axioms.out"), "w").write(txt)
    want = re.findall(r"^#print axioms (\S+)", rd(f"{ME}/drv1_a26_axioms.lean"), re.M); flat = re.sub(r"\s+", " ", txt)
    got = {n: {a.strip() for a in ax.split(",")} for n, ax in re.findall(r"'(\S+)' depends on axioms: \[([^\]]*)\]", flat)}
    odd = [n for n in want if n not in got or not got[n] <= STD]; v2 = rc == 0 and not odd and not re.search(r"\berror\b|sorry", txt)
    say(f"V2 declarations asked: {len(want)}; within Lean's three axioms: {len(want) - len(odd)}; other or missing: {odd or 'none'}; exit {rc}")
    types = ("OPR2.row_S18 : OPR2.RowS18", "OPR2.clock_not_forced : OPR2.ClockNotForced", "DRV1.A26.rowInside : DRV1.A26.RowInside", "DRV1.A26.metricForced : DRV1.A26.MetricForced", "DRV1.A26.sameHole : DRV1.A26.SameHole",
             "DRV1.A26.clockFree : DRV1.A26.ClockFree", "DRV1.A26.clockForced_false : ¬DRV1.A26.ClockForced", "DRV1.A26.otherLambda_false : ¬DRV1.A26.OtherLambda", "DRV1.A26.flowForced_again : OPR2.FlowForced",
             "DRV1.A26.radiusFree : DRV1.A26.RadiusFree", "DRV1.A26.radiusLine : DRV1.A26.RadiusLine", "DRV1.A26.otherSpace : DRV1.A26.OtherSpace", "DRV1.A26.noUniversalHorizonAtAll : DRV1.A26.NoUniversalHorizonAtAll",
             "DRV1.A26.noOther_false : ¬DRV1.A26.NoOther", "A26Reader.myJ1 : A26Reader.MyJ1", "A26Reader.readingsAgree : A26Reader.ReadingsAgree")
    miss = [t for t in types if t not in flat]; v5 &= not miss; say(f"V5 the capstone, the clock theorem, J0 to J7 and the reader's J1 have the frozen statements as their types, T1 to T3 their negations: {'yes' if not miss else 'NO: ' + str(miss)}")
    a = [t for t in T if ft[t].result()[0] != 0 and "error" in ft[t].result()[1]]; b = [t for t in K if fine(fk[t].result())]; v4 = len(a) == len(T) == 4 and len(b) == len(K) == 4
    say(f"V4 OPR2's altered files refused: {len(a)} of {len(T)}; their controls accepted: {len(b)} of {len(K)}")
    rc, txt = fm.result(); n, e = len(re.findall("error: Type mismatch", txt)), len(re.findall(r"\berror\b", txt)); w = rc != 0 and n == e == 6; v4 &= w
    say(f"V4 drv1_a26_mutate.lean: exit {rc}, {e} errors, {n} of them type mismatches, 6 expected (refused as it must be: {'yes' if w else 'NO'})")
    ok = v0 and v2 and v4 and v5; say(f"largest single process {max(PEAK):.2f} GB, at most {jobs} at a time"); say("PROVE:", "PASS" if ok else "FAIL"); save("drv1_a26_prove.out")
    if ok: shutil.rmtree(BUILT)
    return ok


def use():
    """every table row of the spine, and every line of a postulate, that leans on the row or on a theorem about the hole"""
    L = rd(f"{ME}/SPINE.md").split("\n"); hole = r"\bS18\b|OPR2|BHS1\.(?!rM_)|BHS1H|killing_horizon|shadow_b|photon_sphere|stealth"; rows = []
    for i, l in enumerate(L):
        if l.startswith("| ") and re.search(hole, l): rows.append((i + 1, re.match(r"\| *([^|]+?) *\|", l).group(1)))
    say(f"V6 table rows of SPINE.md that name S18 or a theorem about the hole: {rows}")
    P = rd(f"{ME}/POSTULATES.md").split("\n"); say(f"V6 lines of POSTULATES.md that name it: {[i + 1 for i, l in enumerate(P) if re.search(hole, l)] or 'none'}")
    G = [i + 1 for i, l in enumerate(L) if re.match(r"\| G\d", l) and re.search(hole, l)]; say(f"V6 gate rows that name it: {G or 'none'}")
    open_ = [(i + 1) for i, l in enumerate(L) if "S18 OPEN)" in l and "P14" in l]; say(f"V6 lines that use '(S18 OPEN)' for P14's boundary, the join: {open_}")
    say("USE: listed; the comparison is in SPINE.md, A26"); save("drv1_a26_use.out"); return True


if __name__ == "__main__":
    sys.exit(0 if {"record": record, "build": build, "prove": prove, "use": use}[sys.argv[1]]() else 1)
