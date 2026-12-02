"""Compile the stated implications and challenge three hypotheses independently."""
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1] / "fable_independent_2026/lean_2026"
filename = sys.argv[1] if len(sys.argv) == 2 else "Rule6.lean"
files = {"Rule6.lean", "MixedHalo.lean", "PureShock.lean", "ClockFocus.lean", "ClockFamily.lean", "DBITwoGates.lean", "CurvatureClock.lean", "WaveClock.lean", "EpochClock.lean", "FrameCone.lean"}
if len(sys.argv) > 2 or filename not in files:
    raise SystemExit("Usage: python3 verify_lean.py [" + "|".join(sorted(files)) + "]")
SOURCE = HERE / filename
source = SOURCE.read_text()


def run(*args):
    return subprocess.run(["lake", "env", "lean", *args], cwd=PROJECT,
                          capture_output=True, text=True, timeout=120)


version = run("--version")
assert version.returncode == 0
print(version.stdout.strip())
print(filename, "SHA256", sha256(SOURCE.read_bytes()).hexdigest())
checked = run(str(SOURCE))
print(checked.stdout, end="")
assert checked.returncode == 0, checked.stderr
assert "sorryAx" not in checked.stdout and not re.search(r"\b(sorry|admit)\b", source)
assert checked.stdout.count("depends on axioms:") == source.count("\ntheorem ")

controls = [
    ("unpolarized trace allowed", "(hdef : 0 < deficit)", "(hdef : 0 ≤ deficit)"),
    ("opposite spatial current", "rho * G * v - lam * P * G", "rho * G * v + lam * P * G"),
    ("arbitrarily small dust mass", "(hD : L / 2 ≤ D)", "(hD : 0 ≤ D)")
]
if filename == "MixedHalo.lean":
    controls = [
        ("strengthened Legendre factor", "2 * (-t - Real.log", "3 * (-t - Real.log"),
        ("wrong sign of radial stress balance", "r*de = -2*d) :", "r*de = 2*d) :"),
        ("wrong sign for inverse clock response",
         "HasDerivAt (fun x => -(Q x)⁻¹) (1/(2*massSq))",
         "HasDerivAt (fun x => (Q x)⁻¹) (1/(2*massSq))")
    ]
if filename == "PureShock.lean":
    controls = [
        ("wrong sign of the momentum pressure jump", "j2*X₁ + p₁ =", "j2*X₁ - p₁ ="),
        ("wrong Taub defect sign", "=\n    q*(y₁-y₂)*(x₁-x₂)", "=\n    -q*(y₁-y₂)*(x₁-x₂)"),
        ("allow vanishing DBI parameter", "(hq : 0 < q)", "(hq : 0 ≤ q)")
    ]
if filename == "ClockFocus.lean":
    controls = [
        ("reverse the cell-spacing bound", "(hd : r/2 ≤ d)", "(hd : d ≤ r/2)"),
        ("reverse the self-gravity bound", "r^2*acc ≤ -M", "r^2*acc ≥ -M"),
        ("reverse the acceleration sign", "a t ≤ 0)", "a t ≥ 0)")
    ]
if filename == "ClockFamily.lean":
    controls = [
        ("response mass ordered the wrong way", "(hmono : x ≤ y → M x ≤ M y)", "(hmono : x ≤ y → M y ≤ M x)"),
        ("reversed convex clock inequality", "(1-t+t*d)^(-(3/2 : ℝ)) ≤", "(1-t+t*d)^(-(3/2 : ℝ)) ≥"),
        ("reverse the elapsed phase constraint", "delta*T ≤ off₁-off₀", "off₁-off₀ ≤ delta*T")
    ]
if filename == "DBITwoGates.lean":
    controls = [
        ("replace the redshift-three growth floor by 0.1 per Mpc",
         "(hgrowth : 630.957 ≤", "(hgrowth : 0.1 ≤"),
        ("match turnaround to today's density instead of 149.85 times today's density",
         "(hturn : e L y = (5.55 : ℝ)*27*e L x)", "(hturn : e L y = e L x)")
    ]
if filename == "CurvatureClock.lean":
    controls = [
        ("drop convex support at all but one density",
         "(hsupport : ∀ j, 0 < j →", "(hsupport : ∀ j, j = 1 →"),
        ("allow a constant exterior clock",
         "(hdrift : 0 < flrw)", "(hdrift : 0 ≤ flrw)"),
        ("allow zero weight on a material fold",
         "(hm : 0 < m)", "(hm : 0 ≤ m)"),
        ("count a second passage as additional charge",
         "(he : eta ≤ 1)", "(he : eta ≤ 2)")
    ]
if filename == "WaveClock.lean":
    controls = [
        ("allow a vanishing Jacobian product",
         "(hj : rho*dr=1)", "(hj : rho*dr=0)"),
        ("allow unit destructive amplitude",
         "(hz : ‖z‖ ≤ 9/10)", "(hz : ‖z‖ ≤ 1)"),
        ("use an identity transformation for the z component of the boost",
         "(hz : (3/4)*t+(5/4)*z=z)", "(hz : z=z)")
    ]
if filename == "EpochClock.lean":
    controls = [
        ("allow increasing expansion rate in the virial derivative", "(hg : 0 ≤ g)", "(hg : g ≤ 0)"),
        ("permit a deficient potential cap", "(hK : k ≤ kmax)", "(hK : kmax ≤ k)"),
        ("reverse the virial monotonicity hypothesis", " + cap*U ≤ V*((1-t)", " + cap*U ≥ V*((1-t)")
    ]
if filename == "FrameCone.lean":
    controls = [
        ("remove null convexity margin", "(hQ : 7/10 ≤ Q)", "(hQ : 0 ≤ Q)"),
        ("give the second orientation the same sign", "(hx : x < 0)", "(hx : 0 < x)"),
        ("allow the upper spatial margin to be positive", "(hs : S ≤ -2+2*a)", "(hs : S ≤ 2+2*a)")
    ]
with tempfile.TemporaryDirectory() as tmp:
    for i, (label, original, replacement) in enumerate(controls):
        assert source.count(original) == 1
        path = Path(tmp) / f"Mutated{i}.lean"
        path.write_text(source.replace(original, replacement))
        trial = run(str(path))
        assert trial.returncode != 0 and "error:" in trial.stdout, (label, trial.stdout, trial.stderr)
        assert "unexpected token" not in trial.stdout and "failed to open" not in trial.stdout
        print("Control rejected:", label)
