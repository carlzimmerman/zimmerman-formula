#!/usr/bin/env python3
"""DRV1 A25: the checks V0 to V6 of FROZEN_CRITERIA_A25.md on lanes FEX1 to FEX6 and on A25's own join.
    python3 -B drv1_a25_checks.py record    V0, V3       -> drv1_a25_record.out
    python3 -B drv1_a25_checks.py build     V1, V2, V4, V5   -> drv1_a25_build.out, drv1_a25_axioms.out (compiles into an empty folder under TMPDIR, removed at the end)
    python3 -B drv1_a25_checks.py use       V6           -> drv1_a25_use.out
Nothing of the lanes is written to. Information only."""
import os, re, subprocess as sp, sys, tempfile, shutil, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); LIB = os.path.join(REPO, "fable_independent_2026", "lean_2026")
ME = "closure_2026_12_10/DRV1_derivation_spine"; C = "closure_2026_12_22/"; LANES = [C + "FEX1_field_everywhere", C + "FEX5_field_smooth", C + "FEX6_every_shape"]
GRAV = "astra_63_push/gravity"; GMODS = "S2b/FormB Gap Modular Domain Source Trial Minimum WeakTest LocalL2 Gradients WholeSpace".split()
FROZEN = {LANES[0] + "/FEX1_Statement.lean": "8fa2d4804c", LANES[0] + "/FEX2_Statement.lean": "e485e8f690", LANES[0] + "/FEX3_Statement.lean": "c5fe97d120",
          LANES[0] + "/FEX4_Statement.lean": "92f88a8067", LANES[1] + "/FEX5_Statement.lean": "3f40d6281e", LANES[2] + "/FEX6_Statement.lean": "ddda218ca3",
          ME + "/drv1_a25_statement.lean": "08de8c5219"}               # origin commits that came before the proofs
OWN = ["drv1_a25_statement", "drv1_a25_join", "drv1_a25_reader"]; STD = {"propext", "Classical.choice", "Quot.sound"}; out = []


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


def modules():
    """module name -> folder, for the lanes and the gravity modules they stand on (MUTATE files left out)"""
    m = {g: GRAV for g in GMODS}
    for l in LANES:
        for f in sorted(os.listdir(os.path.join(REPO, l))):
            if f.endswith(".lean") and "MUTATE" not in f: m[f[:-5]] = l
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
        names = git("ls-tree", "-r", "--name-only", "origin/main", "--", l, text=True).split(); bad = same(names)
        extra = [f for f in sorted(os.listdir(os.path.join(REPO, l))) if f"{l}/{f}" not in names and not f.startswith(("__", "."))]
        ok &= not bad and not extra; say(f"V0 {l.split('/')[1]}: {len(names)} files on origin; different on disk: {bad or 'none'}; on disk only: {extra or 'none'}")
    g = [f"{GRAV}/{m}.lean" for m in GMODS]; bad = same(g); ok &= not bad; say(f"V0 gravity modules: {len(g)}; different on disk: {bad or 'none'}")
    for f, h in FROZEN.items():
        s = git("show", f"{h}:{f}") == open(os.path.join(REPO, f), "rb").read(); ok &= s; say(f"V0 {f.split('/')[-1]} equals the copy committed before the proofs ({h}): {'yes' if s else 'NO'}")
    lib = [n for n in git("ls-tree", "-r", "--name-only", "origin/main", "--", "fable_independent_2026/lean_2026", text=True).split() if re.search(r"/(DRV1|ELV1|SOB1|ELV2)/.*\.lean$", n)]
    bad = same(lib); ok &= not bad; say(f"V0 library sources DRV1, ELV1, ELV2, SOB1 on origin: {len(lib)}; different on disk: {bad or 'none'}")
    mods = modules(); src = [f"{d}/{m}.lean" for m, d in mods.items()] + [f"{ME}/{m}.lean" for m in OWN + ["drv1_a25_axioms", "drv1_a25_mutate"]]
    need = sorted({m for f in src for m in re.findall(r"^import ((?:SOB1|DRV1|ELV1|ELV2)\S*)", rd(f), re.M)})
    r = sp.run(["lake", "build", "--no-build", *need], cwd=LIB, capture_output=True, text=True)
    ok &= r.returncode == 0; say(f"V0 library modules imported ({', '.join(need)}) are built from their present sources: {'yes' if r.returncode == 0 else 'NO: ' + (r.stdout + r.stderr)[-400:]}")
    src += [f"{l}/{f}" for l in LANES for f in os.listdir(os.path.join(REPO, l)) if f.endswith("MUTATE.lean")]
    hits = [(f.split("/")[-1], w) for f in src for w in ("sorry", "admit", "axiom", "native_decide") if re.search(r"\b" + w + r"\b", re.sub(r"#print axioms", "", code(rd(f))))]
    ok &= not hits; say(f"V3 'sorry', 'admit', 'axiom', 'native_decide' in the code of {len(src)} files: {hits or 'none'}")
    say("RECORD:", "PASS" if ok else "FAIL"); save("drv1_a25_record.out"); return ok


def build(jobs=3):
    path = sp.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=LIB, capture_output=True, text=True, check=True).stdout.strip()
    lean = sp.run(["lake", "env", "which", "lean"], cwd=LIB, capture_output=True, text=True, check=True).stdout.strip()
    top = tempfile.mkdtemp(prefix="drv1_a25_"); os.mkdir(os.path.join(top, "S2b")); env = dict(os.environ, LEAN_PATH=f"{top}:{path}", LEAN_NUM_THREADS="2"); t0 = time.time(); peak = [0]
    def one(d, m, keep=True):
        src = os.path.join(REPO, d, m + ".lean")
        c = ["/usr/bin/time", "-l", "nice", "-n", "10", lean, "-R", os.path.join(REPO, d)] + (["-o", os.path.join(top, m + ".olean")] if keep else []) + [src]
        r = sp.run(c, cwd=LIB, env=env, capture_output=True, text=True); s = re.search(r"(^|\n)\s+[\d.]+ real.*", r.stderr, re.S); k = re.search(r"(\d+)\s+maximum resident set size", r.stderr)
        peak.append(int(k.group(1)) / 1e9 if k else 0); return r.returncode, (r.stdout + (r.stderr[: s.start()] if s else r.stderr)).replace(REPO + "/", "")
    lane = modules(); mods = dict(lane, **{m: ME for m in OWN}); deps = {m: [i.replace(".", "/") for i in re.findall(r"^import (\S+)", rd(f"{d}/{m}.lean"), re.M)] for m, d in mods.items()}; done, res = set(), {}
    try:
        with ThreadPoolExecutor(jobs) as ex:
            run = {}
            while len(done) < len(mods):
                for m in mods:
                    if m not in done and m not in run and all(i in done for i in deps[m] if i in mods): run[m] = ex.submit(one, mods[m], m)
                if not run: break                            # nothing running and nothing that could start: a circle in the imports
                for m, f in list(run.items()):
                    if f.done(): res[m] = f.result(); done.add(m); del run[m]; print(f"{time.time() - t0:6.0f} s {m} exit {res[m][0]}", flush=True)
                time.sleep(0.2)
        fine = lambda m: m in res and res[m][0] == 0 and not re.search(r"\berror\b", res[m][1])
        good = [m for m in lane if fine(m)]; v1 = len(good) == len(lane)
        say(f"V1 modules of the lanes and of gravity compiled from source into an empty folder: {len(good)} of {len(lane)} accepted; not accepted: {[m for m in lane if m not in good] or 'none'}")
        v5 = all(fine(m) for m in OWN); say(f"V5, V7 A25's statement, its join and the reader's own file accepted: {'yes' if v5 else 'NO'}")
        rc, txt = one(ME, "drv1_a25_axioms", False); open(os.path.join(HERE, "drv1_a25_axioms.out"), "w").write(txt)
        want = re.findall(r"^#print axioms (\S+)", rd(f"{ME}/drv1_a25_axioms.lean"), re.M); flat = re.sub(r"\s+", " ", txt)
        got = {n: {a.strip() for a in ax.split(",")} for n, ax in re.findall(r"'(\S+)' depends on axioms: \[([^\]]*)\]", flat)}
        odd = [n for n in want if n not in got or not got[n] <= STD]; v2 = rc == 0 and not odd and not re.search(r"\berror\b|sorry", txt)
        say(f"V2 declarations asked: {len(want)}; within Lean's three axioms: {len(want) - len(odd)}; other or missing: {odd or 'none'}; exit {rc}")
        five = ("restIsEquation : DRV1.A25.RestIsEquation", "oneStateOfRest : DRV1.A25.OneStateOfRest", "roundIsRowS4 : DRV1.A25.RoundIsRowS4", "wrongSign_false : ¬DRV1.A25.WrongSign", "oneWithoutAlone_false : ¬DRV1.A25.OneWithoutAlone")
        miss = [t for t in five if "DRV1.A25." + t not in flat]; v5 &= not miss; say(f"V5 J1, J2, J3 have the frozen statements as their types, T1 and T2 their negations: {'yes' if not miss else 'NO: ' + str(miss)}")
        v4 = True
        for d, m, k in ((LANES[0], "FEX1_MUTATE", 4), (LANES[1], "FEX5_MUTATE", 4), (LANES[2], "FEX6_MUTATE", 4), (ME, "drv1_a25_mutate", 3)):
            rc, txt = one(d, m, False); n, e = len(re.findall("error: Type mismatch", txt)), len(re.findall(r"\berror\b", txt)); w = rc != 0 and n == e == k; v4 &= w
            say(f"V4 {m}.lean: exit {rc}, {e} errors, {n} of them type mismatches, {k} expected (refused as it must be: {'yes' if w else 'NO'})")
    finally:
        shutil.rmtree(top)
    say(f"largest single process {max(peak):.2f} GB, {jobs} at a time"); print(f"{time.time() - t0:.0f} s"); ok = v1 and v2 and v4 and v5; say("BUILD:", "PASS" if ok else "FAIL"); save("drv1_a25_build.out"); return ok


class Done(Exception):
    pass


def use():
    import numpy as np, warnings
    ok = True; L = rd(f"{ME}/SPINE.md").split("\n"); i0 = next(i for i, l in enumerate(L) if l.startswith("### A10: what would close")); rows = []
    for l in L[:i0]:                                         # the tables of the spine: section 1, the gates, the final table; not the dated texts after them
        if l.startswith("| ") and re.search(r"\bS2b\b|D3\.", l): rows.append(re.match(r"\| ([^|]+?) \|", l).group(1).strip())
    say(f"V6 table rows of the spine that cite S2b or a theorem of ELV1.D3: {rows}")
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_10", "HLZ1_helmholtz_curl_term")); sys.argv = ["hlz1_run.py"]; import hlz1_run as HR
    HC = HR.C; HR.FOOT = ("canonical",); HR.P = lambda *a: None                       # the matter is the same on both footings
    r = 10.0 ** np.arange(-6, 2.01, 0.05); sets = {}; given = []; put = HC.Grid.cell_mass
    def look(tag, rho):
        v = []
        for w in (0.0, 0.3, 1.0, 3.0, np.inf):               # rays from the centre: in the plane, slanted, along the axis
            c, s = (1.0, 0.0) if w == 0 else (0.0, 1.0) if np.isinf(w) else (1 / np.hypot(1, w), w / np.hypot(1, w)); v.append(np.asarray(rho(np.maximum(r * c, 1e-12), r * s), float))
        v = np.array(v); near = v[:, r <= 1.0001e-4]; sets.setdefault(tag, []).append((near.max() / near[:, -1].max(), v.min(), bool(np.isfinite(v).all())))
    def grid_mass(g, rho, **k):
        given.append(rho); return put(g, rho, **k)
    def halt(g, rho, *a, **k):
        raise Done(rho)
    def ck(key, fn):                                         # stands in for the program's store of finished solves: runs it up to its first solve and takes the matter from there
        given.clear()
        try: fn()
        except Done as e:
            tb, loc = e.__traceback__, {}
            while tb:
                if tb.tb_frame.f_code.co_name == "fn": loc = tb.tb_frame.f_locals
                tb = tb.tb_next
            rho = e.args[0]
            if not callable(rho):                            # SPARC: disc, bulge and gas rings, put together with the program's own weights, then compared with its cell masses
                w = ([loc["U"]] if loc["pos"].sum() >= 2 else []) + ([1.4 * loc["U"]] if np.any(loc["Vbul"] > 0) else []) + list(loc["wts"]); parts = list(given)
                assert len(w) == len(parts) and min(w) >= 0; Mc = rho; rho = lambda R, z: sum(a * p(R, z) for a, p in zip(w, parts))
                off.append(float(np.abs(put(loc["g"], rho) - Mc).max() / Mc.max()))
            look(key.split("_")[0], rho)
        n = len(fn.__defaults__[0]) if fn.__defaults__ and key.startswith("sparc") else 5
        nan = [float("nan")] * n; return dict(SA=nan, SQ=nan, gA=[1.0] * n, gN=[1.0] * n, y=nan, its=0, change=0.0, gas_fit_rms=0.0)
    off = []; HR.ck, HR.solve_all, HC.Grid.cell_mass, HC.solve_qumond = ck, halt, grid_mass, halt
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); HR.run_class("hud", HR.hud_rows()); HR.STAGE = "agc"; HR.json = type("J", (), dict(dump=staticmethod(lambda *a, **k: None), dumps=staticmethod(lambda *a, **k: ""))); agc(HR); HR.sparc_k3()
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")); import psr1_field as PF
    for lab, tag in PF.select_census()[1]: look("Milky Way", PF.census_density(tag)[0])
    for tag, v in sets.items():
        good = all(f and lo >= 0 and q <= 1.01 for q, lo, f in v); ok &= good
        say(f"V6 {tag}: {len(v)} matter models; largest density within 1e-4 kpc over its value at 1e-4 kpc: at most {max(q for q, _, _ in v):.4f}; least value on five rays from 1e-6 to 100 kpc: {min(lo for _, lo, _ in v):.1e}; {'all bounded and nowhere negative' if good else 'NOT ALL IN THE SCOPE'}")
    ok &= len(sets.get("sparc", [])) == 12 and max(off) < 1e-12 and set(sets) == {"hud", "agc", "sparc", "Milky Way"}
    say(f"V6 SPARC: density put together from the program's own parts against its cell masses: largest difference {max(off):.1e} of the largest cell")
    say("USE:", "PASS" if ok else "FAIL"); save("drv1_a25_use.out"); return ok


def agc(HR):
    """the program's stage agc: same numbers, taken from its source so that nothing is typed again"""
    src = open(HR.__file__, encoding="utf-8").read(); a = src.index("        Vb, Rg9 = 21.4, 9.9"); b = src.index("        out = res", a); import textwrap
    exec(textwrap.dedent(src[a:b]), dict(vars(HR)))


if __name__ == "__main__":
    sys.exit(0 if {"record": record, "build": build, "use": use}[sys.argv[1]]() else 1)
