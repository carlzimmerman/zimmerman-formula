import LCC18_Beside2
import LCC19_Statement
import LCC19_p18Beside1
/-! For the wider class of motions: what LCC18_Beside2 proves of a motion, changed in 1 place where the wider class asks for it. A slice S, and a family of slices with the same moving data that come as near to S as one likes: they are two families as `Fm.Duo` asks. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC18
open LCC15 hiding Fm LB LP LQ LV Lb Lr Lw Mov Slc coer_clock coer_shape fam fam_eqs flat_drift flat_push near_dens pace_flat slc
open LCC1 LCC2 LCC3
open LCC13
open LCC15.Beside (size_of sup_of bd_of lo_of od_zero on_zero od_back charge_le)
open LCC19.Beside
namespace Beside
open LCC18.Beside hiding duo_of even_same
variable {ι : Type*} {l : Filter ι} {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S : Story k}
theorem duo_of (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B) (M : Motion w K J A S) (F : Sheets K J S) (W : Within w K A t S)
    {S' : ι → Story k} {I : ι → Set ℝ} (oI : ∀ i, IsOpen (I i)) (hI : ∀ i, t ∈ I i) (IJ : ∀ i, I i ⊆ J) (M' : ∀ i, Motion w K (I i) A (S' i)) (F' : ∀ i, Sheets K (I i) (S' i))
    (mv : ∀ i, Mov K A t S (S' i)) (pc : ∀ i, Pace A t S (S' i)) (nr : ∀ ε : ℝ, 0 < ε → ∀ᶠ i in l, ∀ p, |six t S (S' i) p| ≤ ε) :
    (∃ o, Fm.Duo A w.c (Km K) (Kh K) l (fun _ => 0) o (fam w (fun _ : ι => S) fun _ => t) (fam w S' fun _ => t)) ∧ Od l (fun _ => 0) fun i x => LQ (S' i) t x - LQ S t x := by
  obtain ⟨o, o0, ol, os⟩ := size_of nr
  have sl := slc oJ hA hK M F ht
  have sl' := fun i => slc (oI i) hA hK (M' i) (F' i) (hI i)
  have E1 : (fam w (fun _ : ι => S) fun _ => t).Eqs A w.c (Km K) (Kh K) := fam_eqs hA hK fun _ => ⟨J, oJ, ht, M, F⟩
  have E2 : (fam w S' fun _ => t).Eqs A w.c (Km K) (Kh K) := fam_eqs hA hK fun i => ⟨I i, oI i, hI i, M' i, F' i⟩
  have E0 : (fam w (fun _ : Unit => S) fun _ => t).Eqs A w.c (Km K) (Kh K) := fam_eqs hA hK fun _ => ⟨J, oJ, ht, M, F⟩
  have ev := fun i => even_same hA hK (oI i) (hI i) (Relabel.motion_mono (IJ i) M) (M' i) (flat_mono (IJ i) F) (F' i) (mv i)
  have st := stuff_flat hK
  have bS : Lb S t = fun x => Real.exp (LB S t x) := funext fun x => (sl.b.2 x).symm
  have bS' : ∀ i, Lb (S' i) t = fun x => Real.exp (LB (S' i) t x) := fun i => funext fun x => ((sl' i).b.2 x).symm
  -- the six
  have nB : Od l o fun i x => LB (S' i) t x - LB S t x := os.at fun _ x => ((0 : Fin 6), x)
  have nB' : Od l o fun i x => deriv (LB (S' i) t) x - deriv (LB S t) x := os.at fun _ x => ((1 : Fin 6), x)
  have nN : Od l o fun i x => LN (S' i) t x - LN S t x := os.at fun _ x => ((2 : Fin 6), x)
  have nN' : Od l o fun i x => deriv (LN (S' i) t) x - deriv (LN S t) x := os.at fun _ x => ((3 : Fin 6), x)
  have nY : Od l o fun i x => LY (S' i) t x - LY S t x := os.at fun _ x => ((4 : Fin 6), x)
  have nY' : Od l o fun i x => deriv (LY (S' i) t) x - deriv (LY S t) x := os.at fun _ x => ((5 : Fin 6), x)
  -- bounds of S
  have br : Bd l fun _ : ι => Lr S t := bd_of hA sl.r.1 sl.r.2.1
  have lr : Lo l fun _ : ι => Lr S t := lo_of hA sl.r.1 sl.r.2.1 sl.r.2.2
  have bB : Bd l fun _ : ι => LB S t := bd_of hA sl.B.cont sl.B.p
  have bB' : Bd l fun _ : ι => deriv (LB S t) := bd_of hA sl.B.c sl.B.p'
  have bN : Bd l fun _ : ι => LN S t := bd_of hA sl.N.cont sl.N.p
  have lN : Lo l fun _ : ι => LN S t := lo_of hA sl.N.cont sl.N.p sl.N0
  have bN' : Bd l fun _ : ι => deriv (LN S t) := bd_of hA sl.N.c sl.N.p'
  have bY' : Bd l fun _ : ι => deriv (LY S t) := bd_of hA sl.Y.c sl.Y.p'
  -- the pull
  have o1 : On l (fun _ => 1) o := .one ol (.self o)
  have tN : Tw l o (fun i => LN (S' i) t) fun _ => LN S t := .of bN nN o1
  have tB : Tw l o (fun i => LB (S' i) t) fun _ => LB S t := .of bB nB o1
  have tY : Tw l o (fun i => deriv (LY (S' i) t)) fun _ => deriv (LY S t) := .of bY' nY' o1
  have tr : Tw l o (fun i => Lr (S' i) t) fun _ => Lr S t := .of br (od_zero fun i x => by rw [(mv i).r, sub_self]) o1
  have g2 : ∀ {T : Story k} {L : Set ℝ}, IsOpen L → t ∈ L → Motion w K L A T → Sheets K L T → Slc A t T → ∀ x,
      deriv (LY T t) x / (LN T t x * Lr T t x * Real.exp (LB T t x)) = gs w.c (w.thr (T.F.mu (pt t 0))) (LP T t x / Real.exp (LB T t x) ^ 2) := fun {T L} oL hL MT FT s x => by
    rw [(flat_push oL hA hK MT FT hL x).deriv, s.b.2]
    have := s.N0 x; have := s.r.2.2 x; have := s.b.1 x
    field_simp
  have lNr : Lo l fun i x => LN (S' i) t x * Lr (S' i) t x * Real.exp (LB (S' i) t x) := ((lN.near nN ol).mul (lr.near (od_zero fun i x => by rw [(mv i).r, sub_self] : Od l o _) ol)).mul (.exp tB.bl)
  have ng : Od l o fun i x => gs w.c (w.thr ((S' i).F.mu (pt t 0))) (LP (S' i) t x / Real.exp (LB (S' i) t x) ^ 2) - gs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Real.exp (LB S t x) ^ 2) :=
    (tY.div ((tN.mul tr).mul tB.exp) lNr ((lN.mul lr).mul (.exp bB))).d.congr fun i x => by
      rw [g2 (oI i) (hI i) (M' i) (F' i) (sl' i), g2 oJ ht M F sl]
  -- the bits
  have bw : Bd l fun (_ : ι) (p : Bit (Km K)) => Lw S p.1.1 t p.1.2 := by
    choose C C0 h using fun j => sup_of hA (sl.w j).1 (sl.w j).2
    exact ⟨∑ j, C j, Finset.sum_nonneg fun j _ => C0 j, .of_forall fun _ p => (h _ _).trans (Finset.single_le_sum (fun j _ => C0 j) (Finset.mem_univ _))⟩
  obtain ⟨R, R0, dn⟩ := near_dens oJ hA hK M F ht
  have dn := dn.self_of_nhds
  -- the uneven growth is told by matter, the wave and one number
  have eU : ∀ i x, LU (S' i) t x = LU S t x := fun i x => by unfold LU; rw [(mv i).r, show Lz (S' i) t = Lz S t from funext (mv i).z]
  have nQ : Od l (fun _ => 0) fun i x => LQ (S' i) t x - LQ S t x := tell (c := 4 * Real.pi * w.c.G) hA (m := Km K) (X1 := fun _ j => LX S j t) (X2 := fun i j => LX (S' i) j t) (w1 := fun _ j => Lw S j t) (w2 := fun i j => Lw (S' i) j t)
    (g1 := fun _ x => LZ S t x * deriv (Lz S t) x) (g2 := fun i x => LZ (S' i) t x * deriv (Lz (S' i) t) x) (fun j => (st j).2.2.1) (fun j => (st j).1)
    (fun _ j => (sl.X j).1) (fun i j => ((sl' i).X j).1) (fun _ j => (sl.w j).1) (fun i j => ((sl' i).w j).1) (fun _ => sl.Q.1) (fun i => (sl' i).Q.1) (fun _ => sl.Q.2) (fun i => (sl' i).Q.2) (fun _ => sl.Z.1.mul sl.z.c) (fun i => (sl' i).Z.1.mul (sl' i).z.c)
    (fun _ φ φ' T => flat_drift oJ hA hK M F ht T) (fun i φ φ' T => flat_drift (oI i) hA hK (M' i) (F' i) (hI i) T) bw (od_zero fun i p => sub_eq_zero.2 ((mv i).X _ _ p.2)) (od_zero fun i p => sub_eq_zero.2 ((mv i).w _ _ p.2))
    (od_zero fun i x => by rw [(mv i).Z, show Lz (S' i) t = Lz S t from funext (mv i).z, sub_self]) ⟨R, R0, .of_forall fun _ => dn⟩ (on_zero fun i => sub_eq_zero.2 (mv i).Q)
  -- one sign
  obtain ⟨lo, hi, d, C, Re, Sh⟩ := W
  have cN := coer_clock oJ hA hK M F ht Re
  have cB := coer_shape oJ hA hK M F ht Re Sh
  rw [bS] at cN cB
  obtain ⟨a, a0, a', a0', cN⟩ := cN
  obtain ⟨b, b0, cB⟩ := cB
  exact ⟨⟨o, {
    hA := hA
    E1 := E1
    E2 := E2
    m0 := fun j => (st j).2.2.1
    mc := fun j => (st j).1
    hc := fun j => (st j).2.2.2.1.mul continuous_const
    hm := charge_le hC fun j => (st j).2.2.1
    e0 := fun _ => le_rfl
    o0 := o0
    ol := ol
    eo := on_zero fun _ => rfl
    r := od_zero fun i x => sub_eq_zero.2 ((mv i).r x)
    X := od_zero fun i p => sub_eq_zero.2 ((mv i).X _ _ p.2)
    w := od_zero fun i p => sub_eq_zero.2 ((mv i).w _ _ p.2)
    ka := on_zero fun i => by change (Lk (S' i) t ^ 2 / 3 - w.Lam) - (Lk S t ^ 2 / 3 - w.Lam) = 0; rw [(mv i).k, sub_self]
    th := on_zero fun i => by change w.thr ((S' i).F.mu (pt t 0)) - w.thr (S.F.mu (pt t 0)) = 0; rw [(ev i).1, sub_self]
    nu := on_zero fun i => sub_eq_zero.2 (ev i).2
    V := on_zero fun i => by
      have v := (mv i).V
      unfold LV at v; rw [bS, bS'] at v
      exact sub_eq_zero.2 v
    Q := od_eff nQ (od_zero fun i x => sub_eq_zero.2 ((mv i).Z x))
    U := od_zero fun i x => sub_eq_zero.2 (eU i x)
    pace := on_zero fun i => by
      have v := pace_flat (oI i) hA hK hC (Relabel.motion_mono (IJ i) M) (M' i) (flat_mono (IJ i) F) (F' i) (hI i) (pc i)
      rw [bS, bS'] at v
      exact sub_eq_zero.2 v
    nB := nB
    nB' := nB'
    nN := nN
    nN' := nN'
    nY := nY
    ng := ng
    br := br
    lr := lr
    bB := bB
    bB' := bB'
    bN := bN
    lN := lN
    bN' := bN'
    bQ := bd_of hA (E0.cQ ()) (E0.pQ ())
    bU := bd_of hA sl.U.1 sl.U.2
    bY := bd_of hA sl.Y.cont sl.Y.p
    bg := bd_of hA (E0.cg ()) (E0.pg ())
    bw := bw
    bka := .const _
    bth := .const _
    bnu := .const _
    bc := .const _
    d1 := ⟨R, R0, .of_forall fun _ => dn⟩
    d2 := ⟨R, R0, .of_forall fun i φ φ' T h => by
      refine le_of_eq_of_le (Finset.sum_congr rfl fun j _ => Rd_congr fun q => ?_) (dn φ φ' T h)
      change Km K j q * φ (LX (S' i) j t q) = Km K j q * φ (LX S j t q)
      by_cases z : Km K j q = 0
      · rw [z, zero_mul, zero_mul]
      · rw [(mv i).X j q z]⟩
    kN := ⟨a, a0, a', a0', .of_forall fun _ => cN⟩
    kB := ⟨b, b0, .of_forall fun _ => cB⟩ }⟩, nQ⟩
end Beside
end LCC19
