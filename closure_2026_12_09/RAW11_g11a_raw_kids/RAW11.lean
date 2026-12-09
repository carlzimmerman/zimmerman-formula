/- RAW11 (G11a rebuilt from the raw KiDS shear): the word arithmetic of raw11_grade.json.
Certifies the bookkeeping only (group tests, the chi^2 line at 44 degrees of freedom, the control gate, the word),
not the numbers, the data or the code. Units: A and sigma in 1e-9; chi^2 in 1e-6.
chi^2 line: p >= 0.01 at 44 dof <=> chi^2 <= 68.709512 (scipy chi2.isf(0.01, 44), floored to 1e-6).
Word: NO VERDICT if any control fails; else PASSES if CENTRAL passes; else NOT DECIDED if a credible rescue cell
exists; else FAILS. K-plant-exact: max deviation 1e-4 units, line 300 (0.03).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. decide only. Adopts nothing. -/
namespace RAW11
def one : Int := 1000000000
def chiLine : Int := 68709512
def groupPass (p : Int × Int) : Bool := decide (p.1 - one ≤ 2 * p.2 ∧ one - p.1 ≤ 2 * p.2)
def rowPass (gs : List (Int × Int)) (c2 : Int) : Bool := gs.all groupPass && decide (c2 ≤ chiLine)
-- word codes: 2 NO VERDICT, 1 PASSES, 0 NOT DECIDED, -1 FAILS
def word (controls central rescue : Bool) : Int := if !controls then 2 else if central then 1 else if rescue then 0 else -1

def cK : List (Int × Int) := [(971632575, 97135738), (1008907354, 91038922), (1008452550, 86131160), (1168772963, 92782877), (376088305, 83894929)]
def cKchi : Int := 156444535
def cL : List (Int × Int) := [(1056427312, 75225895), (961338770, 69872384), (997906145, 71434076), (1082827020, 75378682), (423543720, 70499668)]
def cLchi : Int := 141732957
def aK : List (Int × Int) := [(933780495, 93355009), (1015150665, 91663741), (1037998199, 88688046), (1219947023, 96881940), (391185495, 87873321)]
def aKchi : Int := 151549452
def aL : List (Int × Int) := [(1017247643, 72419495), (969110498, 70397090), (1027792837, 73633315), (1130702209, 78767842), (442005258, 73923017)]
def aLchi : Int := 133628183
def devC : Int := 1074
def devA : Int := 1091
def devLine : Int := 300

-- CENTRAL on DR4.1: canonical every group but 1.3-2.7 Mpc passes; alt fails at 0.5-1.1 and 1.3-2.7 Mpc; chi^2 over the line on both
theorem k1000_central_groups : cK.map groupPass = [true, true, true, true, false] ∧ aK.map groupPass = [true, true, true, false, false] := by decide
theorem k1000_central_fails : rowPass cK cKchi = false ∧ rowPass aK aKchi = false := by decide
theorem legacy_central_groups : cL.map groupPass = [true, true, true, true, false] ∧ aL.map groupPass = [true, true, true, true, false] := by decide
theorem legacy_central_fails : rowPass cL cLchi = false ∧ rowPass aL aLchi = false := by decide
-- the control K-plant-exact fails its line on both footings, so the word is NO VERDICT whatever the rescue search reads
theorem plant_exact_fails : devLine < devC ∧ devLine < devA := by decide
theorem words_no_verdict : word (decide (devC ≤ devLine)) (rowPass cK cKchi) true = 2 ∧ word (decide (devA ≤ devLine)) (rowPass aK aKchi) true = 2 := by decide
-- would-be words with the controls taken as passing: NOT DECIDED with a rescue, FAILS without (a1-on cells: none pass)
theorem would_be : word true (rowPass cK cKchi) true = 0 ∧ word true (rowPass cK cKchi) false = -1 := by decide
end RAW11
