"""Compile the stated implications and challenge three hypotheses independently."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1] / "fable_independent_2026/lean_2026"
filename = sys.argv[1] if len(sys.argv) == 2 else "Rule6.lean"
files = {"Rule6.lean", "MixedHalo.lean", "PureShock.lean", "ClockFocus.lean", "ClockFamily.lean", "DBITwoGates.lean", "CurvatureClock.lean", "WaveClock.lean", "EpochClock.lean", "FrameCone.lean", "GravityResponse.lean", "FrozenGaia.lean", "ColdFold.lean", "StationaryWave.lean", "EvenEpochBridge.lean", "VacuumMatching.lean", "ColdComposition.lean", "PolarizationRays.lean"}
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
if filename == "GravityResponse.lean":
    controls = [
        ("reverse the polarization off-diagonal product", "(1-r)*(-d*(1+r))-r*(d*r) = -d", "(1-r)*(-d*(1+r))+r*(d*r) = -d"),
        ("permit a negative pressure response", "(hr : 0 ≤ r)", "(hr : r ≤ 0)"),
        ("drop the crossing shift", ": (u+d)^2 = d+d^2", ": u^2 = d+d^2")
    ]
if filename == "FrozenGaia.lean":
    release = HERE.parents[1] / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
    pipeline = release / "pipeline_dr4.log"
    systematics_file = release / "sigma_sys_dr4.json"
    systematics = json.loads(systematics_file.read_text())
    boxes = {"canonical": ("canonical", 1.1374, 1.1376, 0.0474, 0.0412, 0.0413),
             "alt": ("alt footing", 1.1574, 1.1576, 0.0486, 0.0299, 0.0301)}
    for footing, (label, lo, hi, fmin, bmin, bmax) in boxes.items():
        pattern = rf"^\s*catalog \[a0 {label}\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)\s+\(chi2/bin="
        matches = re.findall(pattern, pipeline.read_text(), re.MULTILINE)
        assert len(matches) == 1
        g, f = map(float, matches[0])
        b = systematics[footing]["b"]
        assert lo <= g <= hi and fmin <= f and bmin <= b <= bmax
        print(f"Verified {footing} inputs: gamma={g}, sigma_fit={f}, sigma_systematic_b={b}")
    for artifact in (pipeline, systematics_file):
        print(artifact.name, "SHA256", sha256(artifact.read_bytes()).hexdigest())
    controls = [
        ("replace the three-sigma exclusion by two-sigma", "gamma-1 < 3*s", "gamma-1 < 2*s"),
        ("loosen the alternate amplitude ceiling", "g ≤ 1.1576", "g ≤ 1.1800"),
        ("allow a canonical statistical error below 0.011", "0.0474 ≤ f", "0.010 ≤ f")
    ]
if filename == "ColdFold.lean":
    controls = [
        ("allow the second shell separation to be lost", "(h₁ : b+gap ≤ d)", "(h₁ : d ≤ b+gap)"),
        ("remove the signed-radius lower bound", "(ha : |a| ≤ r)", "(ha : a ≤ r)"),
        ("give the accessible stock a lower instead of an upper bound",
         "(hstock : μ (Set.Iic qcut) < target)", "(hstock : target < μ (Set.Iic qcut))")
    ]
if filename == "StationaryWave.lean":
    controls = [
        ("reverse inward acceleration inequality", "k^2*f x ≤ acc x", "acc x ≤ k^2*f x"),
        ("remove the constitutive upper margin", "c ≤ 0.000018", "c ≤ 1"),
        ("reverse the exterior charge lower bound", "η*total ≤ co", "co ≤ η*total")
    ]
if filename == "EvenEpochBridge.lean":
    controls = [
        ("halve the radiation kernel primitive", "a^4 / 20", "a^4 / 40"),
        ("drop the upper bound on the signed virial remainder", "(hR : R ≤ cap)", "(hR : cap ≤ R)"),
        ("permit a galaxy mass above the cosmological floor", "(hgal : m ≤ 4.08)", "(hgal : m ≤ 58)")
    ]
if filename == "VacuumMatching.lean":
    controls = [
        ("double the inferred minimum matching density", "2*r/(1-r^2) ≤ x", "4*r/(1-r^2) ≤ x"),
        ("reverse the finite-energy tail condition", "(hi : omega ≤ qVac)", "(hi : qVac ≤ omega)")
    ]
if filename == "ColdComposition.lean":
    controls = [
        ("erase the radial slip allowance on the outer aperture", "b q ≤ r+ε}", "b q ≤ r}"),
        ("double the critical baryonic acceleration numerator", "↔ A=f*(f+1)*B", "↔ A=2*f*(f+1)*B"),
        ("reverse the charge-stock requirement", "(hc : M ≤ C)", "(hc : C ≤ M)")
    ]
if filename == "PolarizationRays.lean":
    controls = [
        ("exclude genuine transverse waves from the dispersion", "w^2=A*p^2+B*q^2", "w^2=A*p^2"),
        ("underestimate the compression cost", "20*u^2*z^2", "10*u^2*z^2"),
        ("allow order-one stiffness beyond the cone margin", "g ≤ 682/1000", "g ≤ 2")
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
