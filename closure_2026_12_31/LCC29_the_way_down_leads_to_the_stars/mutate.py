"""Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

LCC29: do the proofs bite? Each altered copy changes ONE thing in ONE file and Lean must REFUSE it, in the theorem
that is meant; the files as they stand must pass.

    nice -n 10 python3 -B closure_2026_12_31/LCC29_the_way_down_leads_to_the_stars/mutate.py > mutate.out

Copies go to a temporary folder and are removed. At most two Lean processes at once. A refused copy shows that the
proof leans on that number or demand as it is written. That an altered statement is FALSE is shown by the theorems of
LCC29_FalseVariants.lean, not here.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import concurrent.futures, pathlib, re, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check  # noqa: E402

M = [  # file, what is altered, as it stands, altered, the theorem that must break
    ("LCC29_Ways", "T3: the two star balls may overlap",
     "theorem one_foot_only {F : E → E} (hF : Tame F) {x s s' : E} {R R' : ℝ} (apart : R + R' < ‖s - s'‖) :",
     "theorem one_foot_only {F : E → E} (hF : Tame F) {x s s' : E} {R R' : ℝ} (apart : R - R' < ‖s - s'‖) :",
     "one_foot_only"),
    ("LCC29_Ways", "the pull on the way in may point outward",
     "(inward : ∀ y, R ≤ ‖y - s‖ → ‖y - s‖ ≤ ρ → inner ℝ (F y) (y - s) ≤ -κ) :",
     "(inward : ∀ y, R ≤ ‖y - s‖ → ‖y - s‖ ≤ ρ → inner ℝ (F y) (y - s) ≤ κ) :", "comes_in"),
    ("LCC29_Ways", "arrival a quarter earlier than (r^3 - R^3)/(3 kappa)",
     "∃ a, 0 ≤ a ∧ a ≤ (‖x - s‖ ^ 3 - R ^ 3) / (3 * κ) ∧ ‖g a - s‖ ≤ R := by",
     "∃ a, 0 ≤ a ∧ a ≤ (‖x - s‖ ^ 3 - R ^ 3) / (4 * κ) ∧ ‖g a - s‖ ≤ R := by", "in_by"),
    ("LCC29_Bodies", "the potential outside falls as 1/r^2",
     "p.pot G x = -(G * p.mass / ‖x - p.c‖) := by", "p.pot G x = -(G * p.mass / ‖x - p.c‖ ^ 2) := by", "pot_outside"),
    ("LCC29_Bodies", "the pull points up the slope",
     "HasGradientAt (p.pot G) (-(p.pull G x)) x := by", "HasGradientAt (p.pot G) (p.pull G x) x := by", "pot_slope"),
    ("LCC29_ToTheStars", "T1 (b): no star mass needed",
     "(about : ∀ p ∈ b.stars, p.c = s) (few : ∃ p ∈ b.stars, 0 < p.M R)",
     "(about : ∀ p ∈ b.stars, p.c = s) (few : ∃ p ∈ b.stars, 0 ≤ p.M R)", "halo_leads_to_its_stars"),
    ("LCC29_ToTheStars", "T1 (b): calm pieces up to 2 R off the stars",
     "(seat : ∀ p ∈ b.calm, ‖p.c - s‖ ≤ R ∨ p.M ‖s - p.c‖ = 0) (x : Space)",
     "(seat : ∀ p ∈ b.calm, ‖p.c - s‖ ≤ 2 * R ∨ p.M ‖s - p.c‖ = 0) (x : Space)", "halo_leads_to_its_stars"),
    ("LCC29_ToTheStars", "T1 (c): the calm charge may pull out up to twice as hard as the stars pull in",
     "inner ℝ (pullOf G b.calm y) (y - s) < ‖pullOf G b.stars y‖ * ‖y - s‖) (x : Space) :",
     "inner ℝ (pullOf G b.calm y) (y - s) < 2 * (‖pullOf G b.stars y‖ * ‖y - s‖)) (x : Space) :",
     "leads_to_the_stars"),
    ("LCC29_ToTheStars", "T2 (b): half the mass of the piece would do",
     "(bar : massOf (stars ++ near) * ρ ^ 2 < q.mass * (‖q.c - s‖ - ρ - a) ^ 2)",
     "(bar : massOf (stars ++ near) * ρ ^ 2 < 2 * q.mass * (‖q.c - s‖ - ρ - a) ^ 2)", "foot_of_a_round_piece"),
    ("LCC29_ToTheStars", "T2 (c): 1/b + 1/rho in the potentials",
     "q.mass * (1 / q.R - 1 / ρ))\n    {x : Space}", "q.mass * (1 / q.R + 1 / ρ))\n    {x : Space}",
     "foot_from_the_potentials"),
    ("LCC29_ToTheStars", "T2 (d): 1/82 of the mass would do (81 is the limit at 9 b)",
     "(eightieth : massOf (stars ++ near) ≤ 80 * q.mass)", "(eightieth : massOf (stars ++ near) ≤ 82 * q.mass)",
     "foot_of_a_round_piece_with_numbers"),
    ("LCC29_ToTheStars", "T2 (f): only the mass inside d - rho counted",
     "(bar : inside (stars ++ near) (‖p - s‖ + ρ) * (ρ + e) ^ 3 <",
     "(bar : inside (stars ++ near) (‖p - s‖ - ρ) * (ρ + e) ^ 3 <", "foot_beside_a_round_galaxy"),
    ("LCC29_ToTheStars", "T2 (e), any shape: the wall may be as low as the place itself",
     "(h0 : x ∈ U) (low : ∀ y ∈ frontier U, φ x < φ y) {t : ℝ}",
     "(h0 : x ∈ U) (low : ∀ y ∈ frontier U, φ x ≤ φ y) {t : ℝ}", "barrier_any_shape"),
    ("LCC29_ToTheStars", "T2 (g): a piece four times as heavy has no foot either",
     "(light : m * ‖c - s‖ ^ 2 < inside (stars ++ near) R * b ^ 2)",
     "(light : m * ‖c - s‖ ^ 2 < 4 * inside (stars ++ near) R * b ^ 2)", "too_light_for_a_foot"),
    ("LCC29_ToTheStars", "T2 (h): the torn-off part may pull as hard as the galaxy",
     "(hκ : 0 < κ) (apart : r₁ + b < ‖p - s‖)", "(hκ : 0 ≤ κ) (apart : r₁ + b < ‖p - s‖)", "halo_that_stays"),
    ("LCC29_NoTestNearby", "T4: the same already from radius 4 on, inside the wide ball",
     "theorem same_from_outside (G : ℝ) {y : Space} (hy : 5 ≤ ‖y‖) :",
     "theorem same_from_outside (G : ℝ) {y : Space} (hy : 4 ≤ ‖y‖) :", "same_from_outside"),
    ("LCC29_NoTestNearby", "T4: small ball of calm charge 1 in place of 20",
     "def smallCalm : Piece := evenBall 0 20 (1 / 2)", "def smallCalm : Piece := evenBall 0 1 (1 / 2)", "smallBody_inward"),
    ("LCC29_NoTestNearby", "T4, one ball between: the bit on the near side of the lump is caught too",
     "((2 * d) • e1) 0 1 := by", "((d / 2) • e1) 0 1 := by", "caught_behind_the_lump"),
    ("LCC29_TheMark", "T5: the mark fades on the way down",
     "lam (g T) = Real.exp (μ * T) * lam x := by\n  rcases", "lam (g T) = Real.exp (-(μ * T)) * lam x := by\n  rcases",
     "along"),
    ("LCC29_TheMark", "T5 (b): mu may be nil", "{K : Set E} (hK : IsClosed K) {μ : ℝ} (hμ : 0 < μ)\n    {lam : E → ℝ} (h : IsMark",
     "{K : Set E} (hK : IsClosed K) {μ : ℝ} (hμ : 0 ≤ μ)\n    {lam : E → ℝ} (h : IsMark", "unique"),
    ("LCC29_TheMark", "T5 (b): a bound that bounds nothing",
     "{C : ℝ} (bounded : ∀ x, |lam x| ≤ C) : lam = mark F K μ := by",
     "{C : ℝ} (bounded : ∀ x, |lam x| ≤ |C| + |lam x|) : lam = mark F K μ := by", "unique"),
    ("LCC29_TheMark", "T5: a jump on arrival allowed",
     "    ContinuousOn (fun t => lam (g t)) (Icc 0 T)\n  runs", "    ContinuousOn (fun t => lam (g t)) (Ioo 0 T)\n  runs", "along"),
    ("LCC29_TheMark", "T5 (d): no demand on the surface of the star ball",
     "theorem comes_iff_leads {F : E → E} {x s : E} {R : ℝ}\n    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 0) :",
     "theorem comes_iff_leads {F : E → E} {x s : E} {R : ℝ}\n    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 1) :",
     "comes_iff_leads"),
    ("LCC29_TheMark", "T6 (a): dies out twice as fast",
     "{t : ℝ} (ht : 0 ≤ t) : |u t x| ≤ C * Real.exp (-(ν * t)) := by",
     "{t : ℝ} (ht : 0 ≤ t) : |u t x| ≤ C * Real.exp (-(2 * ν * t)) := by", "dies_out"),
    ("LCC29_TheMark", "T6 (b): there after half the time",
     "(ht : arrival F K x / k ≤ t) : u t x = mark F K (ν / k) x := by",
     "(ht : arrival F K x / (2 * k) ≤ t) : u t x = mark F K (ν / k) x := by", "is_there_in_time"),
    ("LCC29_MarkMore", "the mark without a jump, no demand on the surface",
     "theorem mark_continuous {F : E → E} (hF : Tame F) {s : E} {R μ : ℝ} (hμ : 0 < μ)\n    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 0) :",
     "theorem mark_continuous {F : E → E} (hF : Tame F) {s : E} {R μ : ℝ} (hμ : 0 < μ)\n    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (F y) (y - s) < 1) :",
     "mark_continuous"),
    ("LCC29_MarkMore", "T6 (d): the mark is nil for twice the time of arrival",
     "(early : t < arrival F K x / k) : u t x = 0 := by", "(early : t < 2 * (arrival F K x / k)) : u t x = 0 := by",
     "not_there_before"),
    ("LCC29_MarkMore", "the mark of a lone star body with 2 for 3 in the time of arrival",
     "Real.exp (-(μ * (max 0 (‖x - p.c‖ ^ 3 - p.R ^ 3) / (3 * (G * p.mass)))))\n\n/-- It has slopes",
     "Real.exp (-(μ * (max 0 (‖x - p.c‖ ^ 3 - p.R ^ 3) / (2 * (G * p.mass)))))\n\n/-- It has slopes",
     "loneMark_equation"),
    ("LCC29_FalseVariants", "stars off the foot of a halo of any shape: the halo may pull as hard as the stars, no more",
     "(hη : 0 < η) (hηS : η ≤ S) (hκ : 0 < κ) (weak :", "(hη : 0 < η) (hηS : η ≤ S) (hκ : 0 ≤ κ) (weak :",
     "stars_off_the_foot"),
    ("LCC29_FalseVariants", "stars off the middle: 1/900 of the halo's mass would be too few as well",
     "(light : 1000 * n < m)", "(light : 900 * n < m)", "few_stars_off_the_middle_with_numbers"),
]


def home(text, line):
    """The theorem that a line of a file stands in."""
    last = "(before the first theorem)"
    for i, l in enumerate(text.splitlines(), 1):
        m = re.match(r"(?:@\[simp\] |private |protected )*(?:theorem|lemma) ([A-Za-z0-9_'.]+)", l)
        if m and i <= line:
            last = m.group(1)
    return last


def one(job):
    i, (f, what, old, new, where), folder = job
    text = (HERE / (f + ".lean")).read_text()
    if text.count(old) != 1:
        return False, "%2d. NOT FOUND ONCE (%d) | %s" % (i, text.count(old), what)
    text = text.replace(old, new)
    p = pathlib.Path(folder) / ("Altered%02d.lean" % i)
    p.write_text(text)
    rc, out = check.lean(p, folder)
    places = [home(text, int(n)) for n in re.findall(r"Altered\d+\.lean:(\d+):\d+: error", out)]
    hit = rc != 0 and any(h.split(".")[-1] == where for h in places)
    return hit, "%2d. %-8s %-20s errors %2d, one of them in %s | %s" % (
        i, "REFUSED" if rc != 0 else "ACCEPTED", f, len(places), where if hit else "ANOTHER PLACE: %s" % places[:3], what)


if __name__ == "__main__":
    print(check.LINE)
    with tempfile.TemporaryDirectory(prefix="lcc29m-") as folder:
        base = check.compile_all(folder, say=False)
        print("the files as they stand:", "ALL ACCEPTED" if base else "NOT ACCEPTED", flush=True)
        good = base
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            for hit, said in pool.map(one, [(i, m, folder) for i, m in enumerate(M, 1)]):
                good = good and hit
                print(said, flush=True)
    print("ALL %d ALTERED COPIES REFUSED WHERE MEANT" % len(M) if good else "SABOTAGE CHECK FAILS")
    print(check.LINE)
    sys.exit(0 if good else 1)
