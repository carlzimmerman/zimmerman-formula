"""Compile the standing-interface theorems and challenge two physical inputs."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "StandingFlux.lean"
PROJECT = HERE.parents[3] / "fable_independent_2026/lean_2026"


def command(args, cwd=PROJECT):
    return subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=180)


def compile_lean(path):
    return command(["lake", "env", "lean", str(path)])


def verify_mutation(source, folder, args):
    label, original, replacement, begin, end = args
    assert source.count(original) == 1
    variant = source.replace(original, replacement)
    first = variant[:variant.index("theorem "+begin+" ")].count("\n")+1
    last = variant[:variant.index("theorem "+end+" ")].count("\n")+1
    path = folder / (begin+".lean")
    path.write_text(variant)
    run = compile_lean(path)
    messages = run.stdout+run.stderr
    error = re.search(r":(\d+):\d+: error(?:\([^()]*\))?: ([^\n]+)", messages)
    assert run.returncode != 0 and error, (label, messages)
    assert first <= int(error[1]) < last, (label, error[0], first, last)
    assert "unexpected token" not in messages and "failed to open" not in messages
    return f"REJECTED {label} — {begin}, line {error[1]}: {error[2]}"


def main():
    source = SOURCE.read_text()
    assert not re.search(r"\b(?:axiom|sorry|admit)\b",source)
    version = command(["lake","env","lean","--version"])
    version.check_returncode()
    print(version.stdout.strip())
    rev = command(["git","rev-parse","HEAD"],PROJECT/".lake/packages/mathlib")
    rev.check_returncode()
    print("Mathlib",rev.stdout.strip())
    print(SOURCE.name,"SHA256",sha256(SOURCE.read_bytes()).hexdigest())
    checked = compile_lean(SOURCE)
    checked.check_returncode()
    print(checked.stdout,end="")
    report = checked.stdout+checked.stderr
    assert not any(word in report for word in ("sorryAx","warning:","error:"))
    public = re.findall(r"^theorem (\w+) ",source,re.M)
    for name in public:
        axioms = re.search(f"'StandingFlux\\.{name}' depends on axioms: \\[([^]]*)\\]",report)
        assert axioms and set(axioms[1].split(", ")) <= {"propext","Classical.choice","Quot.sound"}
    print("PASS",len(public),"public theorems")
    # Both altered physical inputs have exact witnesses for the failed proof step.
    speed = Fraction(7,2)
    assert 0 < speed < 4 and 2*(1/speed-Fraction(1,3)) == -Fraction(2,21)
    qi, K, Pi = Fraction(2),Fraction(1),Fraction(1)
    assert qi/2-K*Pi == 0 and K*Pi != -qi/2
    print("Witness for the enlarged speed range: w=7/2 gives normalized cubic floor -2/21.")
    print("Witness for the reversed flux sign: qi=2, K=Pi=1 gives K Pi=+1, required -1.")
    controls = [
        ("allow w<4 in the positive circular-orbit floor",
         "(htimelike : w < 1)", "(htimelike : w < 4)", "metric_floor", "ordinary_trace_ceiling"),
        ("reverse the polarization contribution to radial enthalpy",
         "flux : qi/2 + K*Pi = 0", "flux : qi/2 - K*Pi = 0",
         "interface_identity", "metric_floor")]
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(max_workers=2) as pool:
        results = [pool.submit(verify_mutation,source,Path(tmp),control) for control in controls]
        for result in results:
            print(result.result())


if __name__ == "__main__":
    main()
