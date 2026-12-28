#!/usr/bin/env python3
"""DRV1 A27: the checks V0 to V6 of FROZEN_CRITERIA_A27.md. It uses the functions of drv1_a26_checks.py and repeats A26's checks, because the older half of the row rests on them.
    python3 -B drv1_a27_checks.py record    V0, V3        -> drv1_a27_record.out
    python3 -B drv1_a27_checks.py build     V1            -> drv1_a27_build.out (every module of the lanes, from source, into an empty folder)
    python3 -B drv1_a27_checks.py prove     V2, V4, V5    -> drv1_a27_prove.out, drv1_a27_axioms.out (A26's and A27's own files and the reader's on top of that folder)
    python3 -B drv1_a27_checks.py use       V6            -> drv1_a27_use.out
The project's own build folder is kept off Lean's search path; only Mathlib is used as built. Nothing of the lanes is written to. Information only."""
import json, os, re, shutil, sys
from concurrent.futures import ThreadPoolExecutor
import drv1_a26_checks as c
from drv1_a26_checks import HERE, LANES, ME, OPR, OPR2_CRITERIA, REPO, STD, code, controls, fine, git, modules, rd, same, save, say, sums, twins
c.BUILT = BUILT = os.path.expanduser("~/.cache/drv1_a27_build")                # the empty folder that `build` fills and `prove` uses
A27 = ["drv1_a27_statement", "drv1_a27_flow", "drv1_a27_hole", "drv1_a27_motion", "drv1_a27_rays", "drv1_a27_clocks", "drv1_a27_corner"]; READER = "drv1_a27_reader"
OWN = c.OWN + A27 + ([READER] if os.path.exists(os.path.join(HERE, READER + ".lean")) else [])
FROZEN = {**{m: (k, f"{m}.lean") for m, k in c.A26_CRITERIA.items()}, "drv1_a27_statement": ("ad7f8f3c40", "drv1_a27_statement.lean"), "criteria": ("ad7f8f3c40", "FROZEN_CRITERIA_A27.md")}
TRUE = {"wholeRays": "WholeRays", "fallsIn": "FallsIn", "turnsRound": "TurnsRound", "windsDown": "WindsDown", "exactlyIf": "ExactlyIf", "impactMeaning": "ImpactMeaning", "closeIn": "CloseIn", "circles": "Circles", "everyClock": "EveryClock"}
FALSE = {"oldClause_false": "OldClause", "oldClocks_false": "OldClocks"}


def record():
    ok = True
    for l in LANES:
        names = git("ls-tree", "-r", "--name-only", "origin/main", "--", l, text=True).split(); bad = same(names); ok &= not bad
        say(f"V0 {l.split('/')[1]}: {len(names)} files on origin; different on disk: {bad or 'none'}")
    files = [p for p, _, _ in modules().values()]; bad = same(files); ok &= not bad
    say(f"V0 modules on the import list of OPR2's capstone, HIL1_Vacuity and BHS1.H.Bifurcation added: {len(files)}; different from origin: {bad or 'none'}")
    old = [n for n in git("ls-tree", "-r", "--name-only", "origin/main", "--", ME, text=True).split("\n") if "/drv1_a26" in n]; bad = same(old); ok &= not bad
    say(f"V0 A26's own files: {len(old)} on origin; different on disk: {bad or 'none'}")
    st = rd(f"{OPR}/OPR2_Statement.lean").strip(); crit = git("show", f"{OPR2_CRITERIA}:{OPR}/FROZEN_CRITERIA.md").decode()
    s = st in [b.strip() for b in re.findall(r"```lean\n(.*?)```", crit, re.S)]; ok &= s; say(f"V0 OPR2_Statement.lean equals the Lean text printed in OPR2's criteria ({OPR2_CRITERIA}, before its proofs): {'yes' if s else 'NO'}")
    for k, f in FROZEN.values():
        s = git("show", f"{k}:{ME}/{f}") == open(os.path.join(HERE, f), "rb").read(); ok &= s; say(f"V0 {f} equals the copy committed before the proofs ({k}): {'yes' if s else 'NO'}")
    early = [f for f in git("ls-tree", "-r", "--name-only", "ad7f8f3c40", "--", ME, text=True).split("\n") if re.search(r"/drv1_a27_(?!statement|before)", f)]; ok &= not early
    say(f"V0 proofs of A27 already in the commit of the criteria: {early or 'none'}")
    src = files + [f"{ME}/{m}.lean" for m in OWN + ["drv1_a26_axioms", "drv1_a26_mutate", "drv1_a27_axioms", "drv1_a27_mutate"]] + [f"{OPR}/twins/{t}" for t in twins()] + [f"{OPR}/twins/controls/{t}" for t in controls()]
    hits = [(f.split("/")[-1], w) for f in src for w in ("sorry", "admit", "axiom", "native_decide") if re.search(r"\b" + w + r"\b", re.sub(r"#print axioms", "", code(rd(f))))]
    ok &= not hits; say(f"V3 'sorry', 'admit', 'axiom', 'native_decide' in the code of {len(src)} files: {hits or 'none'}")
    say("RECORD:", "PASS" if ok else "FAIL"); save("drv1_a27_record.out"); return ok


def build(jobs=4):
    shutil.rmtree(BUILT, ignore_errors=True); os.makedirs(BUILT); mods = modules(); before = sums(mods); res = c.compile_all(mods, jobs); good = [m for m in mods if fine(res.get(m))]; same_src = sums(mods) == before
    ok = len(good) == len(mods) and same_src
    say(f"V1 modules compiled from source into an empty folder (OPR2's import list, HIL1_Vacuity, BHS1.H.Bifurcation): {len(good)} of {len(mods)} accepted; not accepted: {[m for m in mods if m not in good] or 'none'}")
    say(f"V1 no source changed while it ran: {'yes' if same_src else 'NO'}; largest single process {max(c.PEAK):.2f} GB, at most {jobs} at a time")
    json.dump(before, open(os.path.join(BUILT, "sources.json"), "w")); say("BUILD:", "PASS" if ok else "FAIL"); save("drv1_a27_build.out"); return ok


def prove(jobs=4):
    stamp = json.load(open(os.path.join(BUILT, "sources.json"))); v0 = stamp == sums(modules()); say(f"the folder of V1 belongs to today's sources, all {len(stamp)} of them: {'yes' if v0 else 'NO'}")
    own = {m: (f"{ME}/{m}.lean", ME, [i for i in re.findall(r"^import (\S+)", rd(f"{ME}/{m}.lean"), re.M) if i in OWN]) for m in OWN}
    res = c.compile_all(own, jobs); bad = [m for m in OWN if not fine(res.get(m))]; v5 = not bad
    say(f"V1, V5 A26's and A27's own files{' and the reader' + chr(39) + 's' if READER in OWN else ''}, {len(OWN)} of them, accepted on top of it: {'yes' if v5 else 'NO: ' + str(bad)}")
    lean, env = c.lean_env(); T, K = twins(), controls()
    with ThreadPoolExecutor(jobs) as ex:
        go = lambda p, r: ex.submit(c.one, lean, env, p, r)
        fx, fm = {a: go(f"{ME}/drv1_{a}_axioms.lean", ME) for a in ("a26", "a27")}, {a: go(f"{ME}/drv1_{a}_mutate.lean", ME) for a in ("a26", "a27")}
        ft, fk = {t: go(f"{OPR}/twins/{t}", f"{OPR}/twins") for t in T}, {t: go(f"{OPR}/twins/controls/{t}", f"{OPR}/twins/controls") for t in K}
    v2, flat = True, {}
    for a in ("a26", "a27"):
        rc, txt = fx[a].result(); want = re.findall(r"^#print axioms (\S+)", rd(f"{ME}/drv1_{a}_axioms.lean"), re.M); flat[a] = re.sub(r"\s+", " ", txt)
        got = {n: {x.strip() for x in ax.split(",")} for n, ax in re.findall(r"'(\S+)' depends on axioms: \[([^\]]*)\]", flat[a])}
        odd = [n for n in want if n not in got or not got[n] <= STD]; v2 &= rc == 0 and not odd and not re.search(r"\berror\b|sorry", txt)
        say(f"V2 {a.upper()}: declarations asked: {len(want)}; within Lean's three axioms: {len(want) - len(odd)}; other or missing: {odd or 'none'}; exit {rc}")
    open(os.path.join(HERE, "drv1_a27_axioms.out"), "w").write(fx["a27"].result()[1])
    s = fx["a26"].result()[1] == open(os.path.join(HERE, "drv1_a26_axioms.out")).read(); v5 &= s; say(f"V5 the older half: Lean prints the same types and axioms as in A26 (drv1_a26_axioms.out): {'yes' if s else 'NO'}")
    miss = [t for t, f in [*((t, f": DRV1.A27.{f}") for t, f in TRUE.items()), *((t, f": ¬DRV1.A27.{f}") for t, f in FALSE.items())] if f"DRV1.A27.{t} {f} " not in flat["a27"] + " "]; v5 &= not miss
    say(f"V5 R0 to R7 and C1 have the frozen statements as their types, T4 and T5 their negations: {'yes' if not miss else 'NO: ' + str(miss)}")
    a = [t for t in T if ft[t].result()[0] != 0 and "error" in ft[t].result()[1]]; b = [t for t in K if fine(fk[t].result())]; v4 = len(a) == len(T) == 4 and len(b) == len(K) == 4
    say(f"V4 OPR2's altered files refused: {len(a)} of {len(T)}; their controls accepted: {len(b)} of {len(K)}")
    for x in ("a26", "a27"):
        rc, txt = fm[x].result(); n, e = len(re.findall("error: Type mismatch", txt)), len(re.findall(r"\berror\b", txt)); w = rc != 0 and n == e == 6; v4 &= w
        say(f"V4 drv1_{x}_mutate.lean: exit {rc}, {e} errors, {n} of them type mismatches, 6 expected (refused as it must be: {'yes' if w else 'NO'})")
    ok = v0 and v2 and v4 and v5; say(f"largest single process {max(c.PEAK):.2f} GB, at most {jobs} at a time"); say("PROVE:", "PASS" if ok else "FAIL"); save("drv1_a27_prove.out"); return ok


def use():
    """every table row of the spine, and every line of a postulate, that leans on the row or on a theorem about the hole"""
    L = rd(f"{ME}/SPINE.md").split("\n"); hole = r"\bS18\b|OPR2|BHS1\.(?!rM_)|BHS1H|killing_horizon|shadow_b|photon_sphere|stealth|light ray|impact parameter"
    say(f"V6 table rows of SPINE.md that name S18, a theorem about the hole or light around it: {[(i + 1, re.match(r'[|] *([^|]+?) *[|]', l).group(1)) for i, l in enumerate(L) if l.startswith('| ') and re.search(hole, l)]}")
    P = rd(f"{ME}/POSTULATES.md").split("\n"); say(f"V6 lines of POSTULATES.md that name it: {[i + 1 for i, l in enumerate(P) if re.search(hole, l)] or 'none'}")
    say(f"V6 gate rows that name it: {[i + 1 for i, l in enumerate(L) if re.match(r'[|] G[0-9]', l) and re.search(hole, l)] or 'none'}")
    say(f"V6 lines that use '(S18 OPEN)' for P14's boundary, the join: {[i + 1 for i, l in enumerate(L) if 'S18 OPEN)' in l and 'P14' in l] or 'none'}")
    say("USE: listed; the comparison is in SPINE.md, A27"); save("drv1_a27_use.out"); return True


if __name__ == "__main__":
    sys.exit(0 if {"record": record, "build": build, "prove": prove, "use": use}[sys.argv[1]]() else 1)
