-- RKZ2: the lane's words from its integer tables (value x 100, written by rkz2_make_lean.py from the JSON outputs).
-- kappa = 1/2 FITTED. Adopts nothing.
def line3 : Int := 300
def line2 : Int := 200
-- published K_z(1.1 kpc) 66.4 +- 2.2: distances in sigma x 100, [canonical, alt]
def dBracket : List Int := [0, 0]
def dRMv : List Int := [0, 0]
def dEF : List Int := [202, 391]
def dHalo : List Int := [0, 0]
-- KZD1's DR4 values at 1.1 and 2.0 kpc: every distance (bracket, RM-v, exact field, halo; both footings)
def dKZD1 : List Int := [0, 33, 0, 7, 21, 23, 21, 7, 15, 43, 15, 28, 4, 37, 4, 28]
-- pulsars (post-result information): largest S between RM-v and the halo, S between RM-v and the exact field,
-- and sigma from RM-v / from the exact field on the line between them; 16 cases (2 compilations x 2 footings x 4 rows)
def sHalo : List Int := [134, 155, 137, 158, 142, 155, 143, 160, 138, 164, 137, 162, 144, 157, 145, 161]
def sEF : List Int := [321, 212, 278, 221, 376, 252, 329, 263, 353, 231, 310, 247, 413, 276, 365, 293]
def fromRMv : List Int := [130, 77, 203, 167, 141, 88, 212, 174, 161, 85, 239, 182, 174, 98, 250, 192]
def fromEF : List Int := [296, 192, 352, 287, 336, 225, 391, 320, 386, 234, 430, 331, 438, 276, 479, 373]

def excluded (d : Int) : Bool := decide (d ≥ line3)
def haloPreferred (dF dH : Int) : Bool := decide (dH ≤ line2) && decide (dF ≥ line3)

theorem bracket_not_excluded : dBracket.all (fun d => !excluded d) = true := by decide
theorem rmv_alone_not_excluded : dRMv.all (fun d => !excluded d) = true := by decide
theorem exact_field_alone_canonical_not_excluded : excluded (dEF.getD 0 0) = false := by decide
theorem exact_field_alone_alt_excluded : excluded (dEF.getD 1 0) = true := by decide
theorem exact_field_alone_alt_halo_preferred : haloPreferred (dEF.getD 1 0) (dHalo.getD 1 0) = true := by decide
theorem kzd1_excludes_nothing : dKZD1.all (fun d => !excluded d) = true := by decide
theorem pulsars_cannot_split_rmv_from_halo : sHalo.all (fun s => decide (s < line2)) = true := by decide
theorem pulsars_rmv_within_three_sigma : fromRMv.all (fun s => decide (s < line3)) = true := by decide

-- PLANTED FALSE: the bracket excluded on the canonical footing. Must not compile.
theorem planted_bracket_excluded : excluded (dBracket.getD 0 0) = true := by decide
