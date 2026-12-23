# FEX1 to FEX4 RESULT: PROVED in Lean. Under the law's equation every isolated body whose matter is spread continuously and ends somewhere has exactly one field on all of space; if the body is round and smooth, that field is the law

> **Note added later on 2026-12-22:** the named gap `InteriorC1` of this page is now proved in Lean, with no cited theorem: `../FEX5_field_smooth/RESULT.md`. Where this page says that the smoothness of bodies that are not round is open, read that page instead. The rest stands as written.

2026-12-22. Information only: adopts nothing, moves no gate word, edits no gate file and no word of the derivation spine. kappa = 1/2, 5.41 and L* are FITTED. The statements hold for every a0 > 0, so for both footings alike.
Statements were committed alone before any proof (d5a16f6d7b, 5240be2179, 203254c890, b9cab2dd7e). `DEPARTURES.md` lists what the reviews changed.

## 1. In plain words

For a galaxy that is not round the law's equation has in general no formula as its solution. It is solved by computer. Three questions stood open in the certified chain: does a solution exist on all of space, is there only one, and is it the law when the body is round?

- **There is one.** Take any continuous, nonnegative density of matter that ends somewhere, of any shape. There is a field, with a potential, that solves the law's equation everywhere in space.
- **There is only one,** up to sets of volume zero, among fields that differ from a round lump's field by a finite energy; in words, nothing else pulls from far away. That condition cannot be dropped, and Lean proves that too: in empty space any even pull from far away solves the same equation.
- **For a round smooth body, centred at the origin, that one field is the law,** g^2/(a0 + g) = G M(r)/r^2 at every radius.
- **The comparison lump must have the right mass.** If a body's field differs from that of a round lump of mass M by a finite energy, the body's mass is M. This is a statement about energy, not about the pull at one far point.
- **Smoothness is now one named gap.** If classical interior smoothness is granted (on paper Lieberman 1991 together with the boundedness of weak solutions; not in Lean's library, not proved here, not read by us), every such body has exactly one continuous field, at every point the gradient of a C^1 potential. For a round smooth body nothing has to be granted.
- **The field tells where the matter is.** Two bodies with the same field are the same body.

This makes the theory's equation a sound one. **It does not make the theory right,** and it brings no gate nearer.

## 2. The theorems

div( |g| g / (a0 + |g|) ) = 4 pi G rho is what the general form `div(K.Df g) = f` becomes for the coefficients `FEX2.law G a0`; Lean checks that (`FEX2.equation`, `FEX2.round_law`).

| theorem | says | word |
|---|---|---|
| `FEX1.fieldEverywhere`, `FEX1.tied` | existence, and the only minimiser of the energy | PROVED |
| `FEX1.A23.roundGalaxy` | a round smooth body has a round field that obeys the law and solves the equation | PROVED |
| `FEX2.oneField` | exactly one field for one isolated body, up to volume zero, in the finite-energy class | PROVED |
| `FEX2.roundIsLaw` | for a round smooth body centred at the origin it is the law | PROVED |
| `FEX3.U.massFromAfar` | a finite-energy match to a round lump of mass M forces the mass M | PROVED |
| `FEX4.roundSmooth`, `FEX4.R.roundSmoothC1` | a round smooth body has exactly one continuous field, at every point, it is the law, and it is the gradient of a C^1 potential | PROVED |
| `FEX4.smoothFromOneTheorem` | every body as above has exactly one continuous field, the gradient of a C^1 potential | **PROVED FROM A NAMED GAP** (`InteriorC1`) |
| `FEX2.field_determines`, `FEX2.not_hollow` | the field fixes the matter; where there is matter the field is not zero | PROVED |

Lean accepts all of them with its three standard axioms (propext, Classical.choice, Quot.sound), no `sorry`, no added hypothesis (`compile.txt`); `InteriorC1` is a hypothesis written into the frozen statement of the last but one row. `build.sh` compiles the whole chain again from source.

Altered statements, each proved FALSE: a source with nonzero total mass (FEX1 A1); the sign of the matter reversed, with the round lump (FEX1) and for the body against an unreversed lump (`FEX3.U.signMatters`; if both are reversed the mirrored field solves it, so only the relative sign is tested); a potential for every field (FEX1 B); one field without the finite-energy condition (FEX2). `compile_twins.txt`, `compile_MUTATE.txt`.
Two agents that had not written the proofs reviewed them and compiled them again from source. The second wrote its own tests (`FEX_Review.lean`): a body of two separate lumps has exactly one field, which is not round; empty space has the zero field; a constant field fails the energy condition and only that.

## 3. What was there before

- The minimiser on all of space for an abstract source: `astra_63_push/gravity/WholeSpace.lean`, 13 December. FEX1 is built on it. Bounded regions: SOB1; uniqueness on bounded regions and with an assumed fall-off: ELV2. The plan on paper: `SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md`.
- On paper: M. Nunez, J. Math. Phys. 54, 082502 (2013), whose abstract announces existence and uniqueness of weak solutions. We have seen only the abstract and did not compare its class of fields with ours. **No new mathematics is claimed.** We know of no earlier machine check; we did not search for one outside this repository.

## 4. What it does not show

- **Smoothness of the field of a body that is not round,** except from the named gap. Without it the field is known up to sets of volume zero, so nothing here gives its value at one point, or an orbit through a point.
- How fast it falls off point by point.
- An even pull from far outside that is not made by the matter in the density: excluded by the finite-energy condition. Two galaxies side by side are covered, if both are put into the density. Moving bodies: not covered.
- Matter with a sharp edge, with jumps or without an end: even balls, thin discs, exponential discs, point masses.
- A round body centred elsewhere has its one field, but that this field is the law about its own centre is not written out in Lean. Nothing is said about flat rotation curves or V^4 = G M a0, or about solutions of infinite energy.
- Rule 6's edge, the cold component, light, growth of structure, kappa, any gate.

## 5. What it means for the derivation chain

Row S2b of the spine (DRV1) asks for existence, uniqueness and smoothness of the field on all of space. The first two are done here, in a more natural class than the chain's own checklist had guessed. **The row is not closed: smoothness (C^1) stays open. It is now one named statement, carried as a hypothesis,** and the row's word is for DRV1 to change, not for this page (`FEX1_SPINE_PATCH.md`).
The other open rows, S12d, S14b and S18, are untouched.
