/- VKZ2 stage 1 (VKZ2_STAGE1_CRITERIA.md): public edge-on HI cubes, AVAILABLE count against the gate 5. decide only.
Per row: b_z in pc (A2 line 1000), i in 0.1 deg (A3 line 850), channel in 10 m/s (A4 line 1000), size in MB
(A6 line 4000), A1 public listing and A5 SPARC rotmod as 0/1. Values from vkz2_audit.json and the Apertif rows
in RESULT.md (UGC 1281: conservative bmaj 27.6" at 5.27 Mpc). Adopts nothing. -/
namespace VKZ2

structure Row where
  pub : Nat      -- A1 (1 = archive listing confirmed)
  bz : Nat       -- A2 b_z [pc]
  inc : Nat      -- A3 [0.1 deg]
  chan : Nat     -- A4 [10 m/s]
  rc : Nat       -- A5 (1 = SPARC rotmod / machine-readable RC + baryons)
  mb : Nat       -- A6 size of the set needed [MB]

def avail (r : Row) : Bool :=
  r.pub == 1 && decide (r.bz ≤ 1000) && decide (r.inc ≥ 850) && decide (r.chan ≤ 1000) && r.rc == 1 && decide (r.mb ≤ 4000)

-- HALOGAS DR1 (Zenodo 10.5281/zenodo.3715549), HR cubes
def n891  : Row := ⟨1, 780, 900, 824, 1, 789⟩
def u4278 : Row := ⟨1, 630, 900, 412, 1, 415⟩
def n5023 : Row := ⟨1, 450, 900, 412, 1, 289⟩
def n5229 : Row := ⟨1, 460, 900, 412, 1, 247⟩
def n4244 : Row := ⟨1, 350, 900, 412, 0, 71⟩
def n4565 : Row := ⟨1, 930, 900, 412, 0, 668⟩
def n4631 : Row := ⟨1, 1180, 850, 412, 0, 600⟩
def u7774 : Row := ⟨1, 2300, 900, 412, 0, 103⟩
def u2082 : Row := ⟨1, 1170, 890, 412, 0, 415⟩
-- Apertif DR1 (ASTRON VO), cube3 + one dirty-beam plane; bz with the full main-lobe major axis
def u1281 : Row := ⟨1, 710, 900, 258, 1, 2133⟩
-- Allaert+2015 VizieR J/A+A/582/A18: NGC 5907 (beam 14.8 x 13.3 at 17.3 Mpc >= 1116 pc, 20.6 km/s)
def n5907 : Row := ⟨1, 1116, 880, 2060, 1, 39⟩
-- NGC 4013: not in HALOGAS DR1, no public cube found
def n4013 : Row := ⟨0, 0, 890, 0, 1, 0⟩

def rows : List Row := [n891, u4278, n5023, n5229, n4244, n4565, n4631, u7774, u2082, u1281, n5907, n4013]
def count : Nat := (rows.filter avail).length

theorem count_is_5 : count = 5 := by decide
theorem gate_reached : count ≥ 5 := by decide
theorem halogas_alone_4 : ([n891, u4278, n5023, n5229, n4244, n4565, n4631, u7774, u2082].filter avail).length = 4 := by decide
-- strict reading of A6 (the full 8.5 GB Apertif beam cube counted in UGC 1281's set): the gate is missed by one
theorem strict_a6_reading_4 : ([n891, u4278, n5023, n5229, n4244, n4565, n4631, u7774, u2082, n5907, n4013].filter avail).length = 4 := by decide
theorem claimed_4013_fails : avail n4013 = false := by decide
theorem n5907_fails : avail n5907 = false := by decide

end VKZ2
