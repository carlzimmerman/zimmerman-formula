"""RCL1: do the theorems bite? Each altered copy of Rules.lean changes ONE rule or number
(first place it is written) and must be REJECTED by Lean; the unaltered file must pass.

    python3 -B closure_2026_12_31/RCL1_rules_certified_in_lean/mutate.py > mutate.out

Copies go to a temporary folder and are removed. A rejected copy shows that the proofs lean on
that rule as written; it does not by itself show the altered rule to be false."""
import concurrent.futures as cf, pathlib, sys, tempfile, time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check  # noqa: E402

M = [("settling keeps 0.85 of the speed -> 1.15", "(17 / 20 * w) ^ 2 - 4 * max H 0", "(23 / 20 * w) ^ 2 - 4 * max H 0"),
     ("breaking pays 4 x cost -> 2 x cost", "w ^ 2 - 4 * cost", "w ^ 2 - 2 * cost"),
     ("wall t^2 (3 - 2t) -> t^2 (3 - t)", "ramp D0 D ^ 2 * (3 - 2 * ramp D0 D)", "ramp D0 D ^ 2 * (3 - ramp D0 D)"),
     ("slope of the wall 12 -> 6", "(12 * (2 * D / D0 - 1) * (1 - (2 * D / D0 - 1)) / D0) D", "(6 * (2 * D / D0 - 1) * (1 - (2 * D / D0 - 1)) / D0) D"),
     ("odds 1 - exp(-x) -> x/(1+x)", "def odds (x : ℝ) : ℝ := 1 - Real.exp (-x)", "def odds (x : ℝ) : ℝ := x / (1 + x)"),
     ("a bit not held may NOT join the cluster", "| Halo.cluster => ¬ held", "| Halo.cluster => held"),
     ("curve E/(1+E) + eps E -> - eps E", "def curve (eps E : ℝ) : ℝ := E / (1 + E) + eps * E", "def curve (eps E : ℝ) : ℝ := E / (1 + E) - eps * E"),
     ("shape energy: q -> q + 1", "+ q / (2 * (hnn - q))", "+ (q + 1) / (2 * (hnn - q))"),
     ("D0 0.0740741 -> 0.0840741", "def pageD0 : ℝ := 740741 / 10000000", "def pageD0 : ℝ := 840741 / 10000000"),
     ("push: the smaller of the two -> the larger", "else min ((D - D0) / eps) (root eps D)", "else max ((D - D0) / eps) (root eps D)")]


def one(job):
    i, (name, old, new), folder, text = job
    t0 = time.time()
    if text.count(old) < 1:
        return i, name, "NOT FOUND", 0, 0.0
    p = pathlib.Path(folder) / ("Altered%02d.lean" % i)
    p.write_text(text.replace(old, new, 1))
    code, out, bad, axioms, n = check.run(p)
    return i, name, "REJECTED" if (code != 0 or bad) else "ACCEPTED", len([l for l in out.splitlines() if ": error" in l]), time.time() - t0


if __name__ == "__main__":
    text = (HERE / "Rules.lean").read_text()
    with tempfile.TemporaryDirectory(prefix="rcl1-") as folder:
        code, out, bad, axioms, n = check.run(HERE / "Rules.lean")
        print("unaltered: %s, %d theorems audited, axioms %s" % ("PASS" if code == 0 and not bad else "FAIL", n, axioms))
        with cf.ThreadPoolExecutor(3) as ex:
            R = sorted(ex.map(one, [(i, m, folder, text) for i, m in enumerate(M, 1)]))
    for i, name, word, nerr, sec in R:
        print("%2d. %-9s errors %2d, %3.0f s | %s" % (i, word, nerr, sec, name))
    ok = code == 0 and not bad and all(r[2] == "REJECTED" for r in R)
    print("ALL %d ALTERED COPIES REJECTED" % len(R) if ok else "MUTATION CHECK FAILS")
    sys.exit(0 if ok else 1)
