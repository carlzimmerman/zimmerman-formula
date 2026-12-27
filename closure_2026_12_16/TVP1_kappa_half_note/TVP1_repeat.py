#!/usr/bin/env python3
"""The repeat of 26 December 2026 that version 1.2 of the note names in Section 7.

  python3 -B TVP1_repeat.py        writes TVP1_repeat.out

The three check programs behind the note are run again in both modes, in a copy outside the project, and their outputs are compared
byte for byte with the stored ones. The Lean files are checked again, the new one and its sabotaged copy included. The project's own
files are only read. An earlier try on the same evening stopped in the third program, because that copy lacked files the program
looks for (criteria, logs, the decision file); this one copies the whole folder.
kappa = 1/2 follows only inside the TVP completion and is FITTED in frozen v3s. Adopts nothing.
"""
import hashlib, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); LANE = os.path.join("deepseek_push", "another_kappa_attempt")
PROG = {5: "kappa5_thermal_derivation", 6: "kappa6_closure", 7: "kappa7_dictionary"}; LEANDIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
LEAN = ["ThermalKappa", "AnotherKappa", "AnotherKappaFollowup", "ClosureKappa", "DictionaryKappa", "RobustKappa", "TVPTKappa"]; AX = "depends on axioms: [propext, Classical.choice, Quot.sound]"
md5 = lambda b: hashlib.md5(b).hexdigest()


def program(k, bad, top):
    env = dict(os.environ); env.pop(f"KAPPA{k}_MUTATE", None)
    if bad: env[f"KAPPA{k}_MUTATE"] = "1"
    r = subprocess.run(["nice", "-n", "10", sys.executable, "-B", PROG[k] + ".py"], cwd=os.path.join(top, LANE), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    old = open(os.path.join(ROOT, LANE, PROG[k] + ("_MUTATE" if bad else "") + ".out"), "rb").read(); same = r.stdout == old
    return same and r.returncode == int(bad), f"{PROG[k]}, {'fault put in' if bad else 'normal'}: exit {r.returncode}, output {'identical to the stored one' if same else 'DIFFERS from the stored one'} (md5 {md5(old)})"


def lean(path, want):
    r = subprocess.run(["nice", "-n", "10", "lake", "env", "lean", path], cwd=LEANDIR, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True); t = r.stdout; name = os.path.basename(path)
    if not want: return r.returncode != 0 and "error" in t, f"{name}: exit {r.returncode}, {len(re.findall('error', t))} errors, as it must"
    n, good = t.count("depends on axioms"), t.count(AX); src = open(os.path.join(LEANDIR, path), encoding="utf-8").read(); twin = os.path.join(ROOT, LANE, name)
    same = not os.path.exists(twin) or open(twin, encoding="utf-8").read() == src
    ok = r.returncode == 0 and n == good == src.count("#print axioms") > 0 and "sorry" not in t and same
    return ok, f"{name}: exit {r.returncode}, {good} of {src.count('#print axioms')} theorems pass on the three standard axioms, {'no sorry' if 'sorry' not in t else 'SORRY'}" + ("" if same else ", BUT THE TWO COPIES DIFFER")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as top:
        os.makedirs(os.path.join(top, "deepseek_push"))
        for x in os.listdir(ROOT):
            if x not in ("deepseek_push", ".git"): os.symlink(os.path.join(ROOT, x), os.path.join(top, x))
        for x in os.listdir(os.path.join(ROOT, "deepseek_push")):
            if x != "another_kappa_attempt": os.symlink(os.path.join(ROOT, "deepseek_push", x), os.path.join(top, "deepseek_push", x))
        shutil.copytree(os.path.join(ROOT, LANE), os.path.join(top, LANE))
        with ThreadPoolExecutor(4) as ex:
            a = [ex.submit(program, k, bad, top) for k in PROG for bad in (False, True)]
            b = [ex.submit(lean, f + ".lean", True) for f in LEAN] + [ex.submit(lean, os.path.join(HERE, "TVP1_moment_pairs.lean"), True), ex.submit(lean, os.path.join(HERE, "TVP1_moment_pairs_MUTATE.lean"), False)]
            res = [f.result() for f in a + b]
    out = ["Repeat of 26 December 2026", ""] + [("pass  " if ok else "FAIL  ") + line for ok, line in res]; bad = sum(not ok for ok, _ in res)
    out += ["", f"REPEAT: {len(res) - bad} of {len(res)} as they must be"]
    print("\n".join(out)); open(os.path.join(HERE, "TVP1_repeat.out"), "w", encoding="utf-8").write("\n".join(out) + "\n"); sys.exit(int(bad > 0))
