"""LCC26: do the proofs bite? Each altered copy changes ONE thing in ONE file and Lean must REFUSE it,
in the theorem that is meant; the files as they stand must pass.

    nice -n 10 python3 -B closure_2026_12_31/LCC26_the_halo_formula_is_the_only_one/mutate.py > mutate.out

Copies go to a temporary folder and are removed. One Lean process at a time. A refused copy shows that the
proof leans on that number or demand as it is written; that the altered statement is FALSE is shown by the
theorems of LCC26_FalseVariants.lean and LCC26_NoDemandToSpare.lean, not here."""
import pathlib, re, sys, tempfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check  # noqa: E402

M = [  # file, what is altered, as it stands, altered, the theorem that must break
    ("LCC26_Motion", "T2: v^2 for v^2/2 in the kept energy",
     "    ‖v t - u‖ ^ 2 / 2 + φ (x t - t • u) + σ * H (x t - t • u) =\n      ‖v t' - u‖ ^ 2 / 2 +",
     "    ‖v t - u‖ ^ 2 + φ (x t - t • u) + σ * H (x t - t • u) =\n      ‖v t' - u‖ ^ 2 +", "halo_energy_kept"),
    ("LCC26_Motion", "T2: the push pulls inward",
     "-(∇ φ (x t - t • u)) - σ • ∇ H (x t - t • u) + a t) t) (t : ℝ) :",
     "-(∇ φ (x t - t • u)) + σ • ∇ H (x t - t • u) + a t) t) (t : ℝ) :", "halo_energy_rate"),
    ("LCC26_Halos", "the even ball: pull with another power of the distance",
     "def ballF (μ R r : ℝ) : ℝ := μ * r / max |r| R ^ 3", "def ballF (μ R r : ℝ) : ℝ := μ * r / max |r| R ^ 2",
     "ballF_is_charge_inside"),
    ("LCC26_OneHalo", "T1: s^2 for s^2/2",
     "(he : s ^ 2 / 2 + W ≠ 0) : T s W (f r) ↔ s ^ 2 / 2 + W < 0 := by",
     "(he : s ^ 2 / 2 + W ≠ 0) : T s W (f r) ↔ s ^ 2 + W < 0 := by", "one_halo_is_enough"),
    ("LCC26_OneHalo", "T1: also at zero energy",
     "(he : s ^ 2 / 2 + W ≠ 0) : T s W (f r) ↔ s ^ 2 / 2 + W < 0 := by",
     "(he : s ^ 2 / 2 + W ≠ 1) : T s W (f r) ↔ s ^ 2 / 2 + W < 0 := by", "one_halo_is_enough"),
    ("LCC26_OneHalo", "T1: also for the bit at rest where nothing pulls",
     "{s W r : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hr : 0 ≤ r) (hlive : 0 < s ∨ 0 < r)\n    (he",
     "{s W r : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hr : 0 ≤ r) (hlive : 0 < s ∨ 0 ≤ r)\n    (he", "one_halo_is_enough"),
    ("LCC26_OneHalo", "T1: (B) asked for l = 1 only, which asks nothing",
     "∀ l s W g : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → (T (l * s) (l ^ 2 * W) g ↔ T s W g)",
     "∀ l s W g : ℝ, l = 1 → 0 ≤ s → 0 ≤ g → (T (l * s) (l ^ 2 * W) g ↔ T s W g)", "mid_scale"),
    ("LCC26_OneHalo", "T1: (A) asked of no halo at all",
     "{T : Test} (hA : SameAlongFalls C T) (hB : NoNewNumber T) (hC1 : HoldsAtRest univ T)",
     "{T : Test} (hA : SameAlongFalls ∅ T) (hB : NoNewNumber T) (hC1 : HoldsAtRest univ T)", "one_rule"),
    ("LCC26_EnergyAlone", "T1: the link with half the speed squared gained",
     "(T s W g ↔ T (√(s ^ 2 + 2 * (W - c))) c 0)", "(T s W g ↔ T (√(s ^ 2 + 1 * (W - c))) c 0)", "energy_alone"),
    ("LCC26_EnergyAlone", "T1 with push: the second half of (C) left empty",
     "(hC1 : ∃ g, 0 < g ∧ T 0 (-1) g) (hC2 : ∃ g, 0 ≤ g ∧ ¬ T 1 0 g)\n    {s W g",
     "(hC1 : ∃ g, 0 < g ∧ T 0 (-1) g) (hC2 : ∃ g, 0 ≤ g ∧ (T 1 0 g ∨ ¬ T 1 0 g))\n    {s W g", "one_rule_with_push"),
    ("LCC26_Density", "T1 with the density read too: (A) asked of single balls only",
     "∀ μ R μ' R' : ℝ, 0 < μ → 0 < R → 0 ≤ μ' → R ≤ R' → ∀ x v : ℝ → Space,",
     "∀ μ R μ' R' : ℝ, 0 < μ → 0 < R → μ' = 0 → R ≤ R' → ∀ x v : ℝ → Space,", "link_with_density"),
    ("LCC26_Direction", "T1 with the direction read too: (A) asked of round wells only",
     "∀ c a b : ℝ, 0 < a → 0 < b → ∀ n : Space, ‖n‖ = 1 →\n  ∀ x v : ℝ → Space,",
     "∀ c a b : ℝ, 0 < a → b = a → ∀ n : Space, ‖n‖ = 1 →\n  ∀ x v : ℝ → Space,", "link_in_well"),
    ("LCC26_AllFive", "T1 with five numbers: (A) asked of round fields only",
     "∀ c k1 k2 k3 : ℝ, 0 ≤ k1 + k2 + k3 → ∀ n1", "∀ c k1 k2 k3 : ℝ, k1 = k2 ∧ k2 = k3 → ∀ n1", "link_in_field"),
    ("LCC26_TheRule", "T2: a bit that does not feel the push is charged with it",
     "T ‖v - u‖ (-P + σ * H) g ↔ ‖v - u‖ ^ 2 / 2 + σ * H < P := by",
     "T ‖v - u‖ (-P + σ * H) g ↔ ‖v - u‖ ^ 2 / 2 + 1 * H < P := by", "the_rule_with_its_factor"),
    ("LCC26_Colours", "T3: the energy is unchanged for the turn U = 1 only",
     "∀ U ∈ unitaryGroup K ℂ, ∀ n ∈ Herm K S,", "∀ U ∈ ({1} : Set (Matrix K K ℂ)), ∀ n ∈ Herm K S,",
     "slopes_commute_in_sum"),
    ("LCC26_Colours", "T3: the law without the i (bits slide down the energy)",
     "HasDerivAt (fun τ => z τ b) z' t ∧ (Complex.I * η) • z' = Y (site t b) *ᵥ z t b",
     "HasDerivAt (fun τ => z τ b) z' t ∧ (1 * η : ℂ) • z' = Y (site t b) *ᵥ z t b", "total_kept"),
    ("LCC26_Colours", "T3: the cap is the SMALLER of the two halos",
     "inColour m (z t) c ≤ max M1 M2 * (star c ⬝ᵥ c).re := by", "inColour m (z t) c ≤ min M1 M2 * (star c ⬝ᵥ c).re := by",
     "larger_halo_is_the_cap"),
    ("LCC26_Colours", "T3: the second halo may have no mass",
     "(hb : star b ⬝ᵥ b = 1) (hab : star a ⬝ᵥ b = 0) (hM1 : 0 < M1) (hM2 : 0 < M2)",
     "(hb : star b ⬝ᵥ b = 1) (hab : star a ⬝ᵥ b = 0) (hM1 : 0 < M1) (hM2 : 0 ≤ M2)", "two_halos_never_one"),
    ("LCC26_Colours", "T3: the parts of a split need not be positive",
     "(hN : ∀ i, (N i).PosSemidef) {M : ℝ}", "(hN : ∀ i, (N i).IsHermitian) {M : ℝ}", "one_colour_cannot_split"),
    ("LCC26_Touch", "T4: both break as soon as w^2/2 pays",
     "MayEnd uj uk Hj Hk .broken .broken ↔ -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 4 := by",
     "MayEnd uj uk Hj Hk .broken .broken ↔ -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 2 := by", "both_break"),
    ("LCC26_Touch", "T4: w may be nil",
     "theorem not_both_in_j (hw : uj - uk ≠ 0) :", "theorem not_both_in_j (hw : uj - uk = uj - uk) :", "not_both_in_j"),
    ("LCC26_Touch", "T4: one breaks alone at the height of the OTHER",
     "MayEnd uj uk Hj Hk .inJ .broken ↔ 0 ≤ Hk := by", "MayEnd uj uk Hj Hk .inJ .broken ↔ 0 ≤ Hj := by",
     "second_breaks_alone"),
]


def home(text, line):
    """The theorem or lemma that a line of a file stands in."""
    last = "(before the first theorem)"
    for i, l in enumerate(text.splitlines(), 1):
        m = re.match(r"(?:private )?(?:theorem|lemma) ([A-Za-z0-9_'.]+)", l)
        if m and i <= line:
            last = m.group(1)
    return last


if __name__ == "__main__":
    good = True
    with tempfile.TemporaryDirectory(prefix="lcc26m-") as folder:
        base = check.compile_all(folder, say=False)
        print("the files as they stand:", "ALL ACCEPTED" if base else "NOT ACCEPTED", flush=True)
        for i, (f, what, old, new, where) in enumerate(M, 1):
            text = (HERE / (f + ".lean")).read_text()
            if text.count(old) != 1:
                print("%2d. NOT FOUND ONCE (%d) | %s" % (i, text.count(old), what), flush=True)
                good = False
                continue
            text = text.replace(old, new)
            p = pathlib.Path(folder) / ("Altered%02d.lean" % i)
            p.write_text(text)
            rc, out = check.lean(p, folder)
            places = [home(text, int(n)) for n in re.findall(r"Altered\d+\.lean:(\d+):\d+: error", out)]
            hit = rc != 0 and any(h.split(".")[-1] == where for h in places)
            good = good and hit
            print("%2d. %-8s %-20s errors %2d, one of them in %s | %s" % (
                i, "REFUSED" if rc != 0 else "ACCEPTED", f, len(places), where if hit else "ANOTHER PLACE: %s" % places[:3], what),
                flush=True)
    print("ALL %d ALTERED COPIES REFUSED WHERE MEANT" % len(M) if base and good else "SABOTAGE CHECK FAILS")
    sys.exit(0 if base and good else 1)
