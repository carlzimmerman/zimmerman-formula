# AMENDMENT A1 — the geometry of an off-centre neighbour (written before the graded table was read)

30 December 2026, wave 1, door D05. `FROZEN_CRITERIA.md` §2.3 fixed the pair term as *"a point
mass at its projected separation (a delta in the enclosed-mass array, carried through the
record's own lens kernel `L15`)"*. While implementing that recipe I found it is the **wrong
representation of an off-centre mass**, and the error is in the direction that *understates*
the term at the inner rings. This amendment records the correction, which was adopted before
the graded table of `w1_pairs.py` was produced. **No threshold of `FROZEN_CRITERIA.md` is
changed; the kill line and φ are exactly as frozen.**

## What was wrong

`L15` (and `L.RESP`) is the response of the G11a stack to a **spherically symmetric** mass
distribution *concentric with the lens*. A shell of mass `M` at radius `R_p` projects to a
ring of surface density at `R = R_p`, so it returns

* `ΔΣ(R) = 0` for `R < R_p`, and
* `ΔΣ(R) = M/(πR²)` for `R > R_p`.

A neighbour is not concentric: it sits at projected separation `R_p` with a line-of-sight
offset, so its **azimuthal average about the lens** is (lens-plane approximation, exact ring
average of a point)

    ΔΣ_n(R) = (M/π) / sqrt( [(R+R_p)² + s²] [(R−R_p)² + s²] ),      s² = d∥² + (30 kpc)²

which is ≈ `M/(πR_p²)` — a flat pedestal — for `R ≪ R_p`, and ≈ `M/(πR²)` for `R ≫ R_p`. The
two shapes differ by the whole inner half of the profile, where the spherical-shell
representation returns zero.

**This is also why the record's own neighbour block (`NBA` in `response.npz`) comes out
negative** (−0.025 to −0.043 M☉/pc² at the outer rings, measured in `w1_pairs.py` control C2):
`nwt14_response.py` builds it from the same concentric-shell basis, so a neighbour can only
ever *subtract* there. The negative neighbour block is a representation artefact, not a
physical statement about neighbours.

## What was done

* The graded pair term is the exact ring average above, in two settings:
  * `ring0` — `d∥ = 0`: every pair taken at the same distance as the lens. **This is the
    maximum** any arrangement of the catalogue's masses at its measured projected separations
    can produce, so it is the most favourable reading the hypothesis can be given.
  * `ringdv` — `d∥ = |Δv|/H(z_lens)`: the line-of-sight separation implied by the measured
    velocity offset (median 3.34 Mpc). The faithful reading.
* The frozen `shell` recipe is **kept and reported** as a third geometry, labelled as the
  wrong-shape diagnostic that the harness itself uses.
* 30 kpc softening regulates the `R = R_p` caustic (the neighbour's own size); it changes no
  ring by more than 1% at R ≤ 2.6 Mpc except within 30 kpc of a pair's caustic.
* The lone-galaxy (p5/p6) side keeps the enclosed-mass (shell) representation, because `RE`
  is built from spherically symmetric profiles and that is the object `RE` consumes.

## Why this cannot be used to weaken the verdict

Both corrections move the pair term **up** on the inner rings and leave the outer rings
essentially unchanged, i.e. they make the hypothesis *stronger* than the frozen recipe did
(φ rises from 0.0022 to 0.0351 on the canonical `search` set). The verdict below is computed
from the most generous of the three geometries (`ring0`) and the most generous self-consistent
mass reading (N3), so any residual doubt about the geometry can only push the answer further
below the 1/3 kill line, not above it.

Termination line: wave 1 amendment A1; information only; adopts nothing; moves no gate word;
κ = ½, 5.41 and L\* FITTED; footings never pooled.
