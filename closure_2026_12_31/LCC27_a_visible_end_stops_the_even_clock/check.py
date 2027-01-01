"""LCC27: compile every Lean file of this lane from source and check which axioms its theorems rest on.

    python3 -B closure_2026_12_31/LCC27_a_visible_end_stops_the_even_clock/check.py

Lean and Mathlib: the toolchain and the built packages of fable_independent_2026/lean_2026, read only. The lane stands on eight files of LCC24; they
are compiled from source, too, and must be the ones that LCC24's own check.out lists. One Lean at a time, two threads, nice 10, each file in the order
of its imports, every result in a fresh folder that is deleted at the end. A file passes only if Lean accepts it, no line says error or sorry, its text
has no sorry, native_decide or axiom of its own, it imports nothing but Mathlib, LCC24 and this lane, and EVERY theorem in it is listed with its axioms
and rests on nothing but Lean's three standard ones.

Writes check.out (the lane) and check_sabotage.out (the altered statements, and five bad files that this program must turn down)."""
import hashlib, os, pathlib, re, subprocess, sys, tempfile, time

HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parent / "LCC24_one_even_slice_at_a_singular_point"
KIT = HERE.parents[1] / "fable_independent_2026" / "lean_2026"
STANDARD = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = r"\b(sorry|admit|native_decide|axiom|unsafe|opaque|implemented_by|extern|reduceBool|ofReduceBool|trustCompiler)\b"


def text_only(t):
    """the file without comments and without the closing list of axioms"""
    t = re.sub(r"/-.*?-/", "", t, flags=re.S)
    t = re.sub(r"--.*", "", t)
    return re.sub(r"(?m)^#print axioms .*$", "", t)


def source(name):
    """the file of a module of this lane or of LCC24, or None"""
    for folder in (HERE, BASE):
        if (folder / (name + ".lean")).exists():
            return folder / (name + ".lean")


def imports(p):
    return re.findall(r"(?m)^import (\S+)", p.read_text())


def order(files):
    """each file after the files it imports, those of LCC24 included"""
    done, out = set(), []

    def visit(p):
        if p in done:
            return
        done.add(p)
        for m in imports(p):
            if source(m):
                visit(source(m))
        out.append(p)

    for p in sorted(files):
        visit(p)
    return out


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def compile_one(lean, libs, build, path):
    env = dict(os.environ, LEAN_PATH=os.pathsep.join([str(build)] + [str(x) for x in libs]), LEAN_NUM_THREADS="2")
    t0 = time.time()
    r = subprocess.run(["nice", "-n", "10", lean, "-R", str(path.parent), "-o", str(build / (path.stem + ".olean")), str(path)],
                       env=env, capture_output=True, text=True, cwd=path.parent)
    out = (r.stdout + r.stderr).replace(str(path.parent) + "/", "").strip()
    return r.returncode, out, time.time() - t0


def judge(path, code, out):
    """(passes, reasons, theorems, audited, axioms)"""
    raw = path.read_text()
    body = text_only(raw)
    ns = re.search(r"(?m)^namespace (\S+)", raw)
    wanted = {f"{ns.group(1)}.{n}" for n in re.findall(r"(?m)^(?:theorem|lemma)\s+(\S+)", raw)} if ns else set()
    flat = re.sub(r"\s+", " ", out)
    named = re.findall(r"'(\S+)' depends on axioms: \[([^\]]*)\]", flat)
    free = re.findall(r"'(\S+)' does not depend on any axioms", flat)
    audited = {n for n, _ in named} | set(free)
    axioms = {a.strip() for _, l in named for a in l.split(",") if a.strip()}
    why = []
    if code != 0:
        why.append(f"exit code {code}")
    if any(re.search(r"\berror\b|\bsorry\b|sorryAx", l) for l in out.splitlines()):
        why.append("a line says error or sorry")
    if re.search(FORBIDDEN, body):
        why.append("forbidden word: " + re.search(FORBIDDEN, body).group(1))
    if [m for m in imports(path) if m != "Mathlib" and not source(m)]:
        why.append("imports something else")
    if axioms - STANDARD:
        why.append("axioms beyond the three: " + ", ".join(sorted(axioms - STANDARD)))
    if not wanted:
        why.append("no theorem")
    if wanted - audited:
        why.append(f"{len(wanted - audited)} theorems without a list of axioms")
    return not why, why, len(wanted), len(wanted & audited), axioms


def bad_files():
    """(what is wrong, text): three made for this, two made from this lane's own files"""
    head, tail = "import Mathlib\nnamespace LCC27\n", "\nend LCC27\n#print axioms LCC27.wrong\n"
    yield "a proof left open", head + "theorem wrong : (1 : ℕ) = 2 := by sorry" + tail
    yield "an axiom of its own", head + "axiom free : (1 : ℕ) = 2\ntheorem wrong : (1 : ℕ) = 2 := free" + tail
    yield "a false step", head + "theorem wrong : (1 : ℕ) = 2 := by norm_num" + tail

    def swap(name, old, new):
        t = (HERE / name).read_text()
        assert t.count(old) == 1, (name, old)
        return t.replace(old, new)

    yield "T2 with the constant 1 in place of 2, its proof unchanged", swap(
        "LCC27_Outside.lean", "(hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) : C ^ 2 ≤ 2 * M * R_b ^ 3 := by",
        "(hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) : C ^ 2 ≤ 1 * M * R_b ^ 3 := by")
    yield "T1 with the density free in sign, its proof unchanged", swap(
        "LCC27_Slice.lean", "  density : ∀ s, 0 < s → 0 ≤ ρ s\n  shells", "  density : ∀ s, 0 < s → ρ s ≤ 0 ∨ 0 ≤ ρ s\n  shells")


def main():
    libs = sorted((KIT / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    lean = subprocess.check_output(["elan", "which", "lean"], cwd=KIT, text=True).strip()
    version = subprocess.check_output([lean, "--version"], text=True).strip().split(",")[0] + ")"
    files = order(list(HERE.glob("LCC27_*.lean")))
    base = [p for p in files if p.parent == BASE]
    main_files = [p for p in files if p.parent == HERE and "SABOTAGE" not in p.name]
    sabotage = [p for p in files if p.parent == HERE and "SABOTAGE" in p.name]
    ok_all = True
    with tempfile.TemporaryDirectory(prefix="lcc27_") as tmp:
        build = pathlib.Path(tmp)

        def table(ps, log):
            nonlocal ok_all
            total, seconds, axioms_all, passed = 0, 0.0, set(), 0
            log(f"{'file':44s} {'sha256':10s} {'theorems':>8s} {'audited':>8s} {'warnings':>8s} {'seconds':>8s}  verdict")
            for p in ps:
                code, out, dt = compile_one(lean, libs, build, p)
                ok, why, n, a, ax = judge(p, code, out)
                log(f"{p.name:44s} {sha(p)[:10]:10s} {n:8d} {a:8d} {out.count(': warning:'):8d} {dt:8.0f}  {'PASS' if ok else 'FAIL: ' + '; '.join(why)}")
                said = "\n".join(l[:240] for l in out.splitlines() if "depends on axioms" not in l)[:4000]
                if not ok and said:
                    log(said)
                total, seconds, passed = total + n, seconds + dt, passed + ok
                axioms_all |= ax
                ok_all &= ok
            log(f"files {len(ps)}, passed {passed} | theorems {total} | seconds {seconds:.0f} | axioms used: {sorted(axioms_all)}")
            return passed == len(ps)

        def writer(name):
            f = open(HERE / name, "w")

            def log(s):
                print(s, flush=True)
                f.write(s + "\n")
                f.flush()
            return f, log

        f, log = writer("check.out")
        log("LCC27: a singular end that can be seen from far stops the even clock. Every file compiled from source into an empty folder.")
        log(version)
        stamp = (HERE / "FREEZE_STAMP.txt").read_text()
        frozen = sha(HERE / "FROZEN_CRITERIA.md") in stamp
        log(f"FROZEN_CRITERIA.md is the page of FREEZE_STAMP.txt: {'yes' if frozen else 'NO'}")
        listed = (BASE / "check.out").read_text()
        same = all(re.search(rf"(?m)^{re.escape(p.name)}\s+{sha(p)[:10]}\b.*PASS$", listed) for p in base)
        log(f"the files of LCC24 below are the ones that LCC24's check.out passes: {'yes' if same else 'NO'}")
        ok_all &= frozen and same
        log("")
        log("What this lane stands on (LCC24, read only):")
        good = table(base, log)
        log("")
        log("This lane:")
        good = table(main_files, log) and good and frozen and same
        log("PASS" if good else "FAIL")
        f.close()

        f, log = writer("check_sabotage.out")
        log("LCC27, sabotage: altered statements, each with a proof in Lean that it is FALSE (each name starts with not).")
        good = table(sabotage, log)
        for p in sabotage:
            for n in re.findall(r"(?m)^theorem (?:\S+\.)?(not_\S+)", p.read_text()):
                log("  proved false: " + n)
        log("")
        log("Five bad files, which this program must turn down:")
        for k, (name, body) in enumerate(bad_files()):
            p = build / f"LCC27_bad_{k}.lean"
            p.write_text(body)
            code, out, dt = compile_one(lean, libs, build, p)
            ok, why, *_ = judge(p, code, out)
            log(f"  {name}: {'ACCEPTED, THE PROGRAM IS BLIND' if ok else 'turned down (' + '; '.join(why) + ')'}")
            good &= not ok
            ok_all &= not ok
        log("PASS" if good else "FAIL")
        f.close()
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
