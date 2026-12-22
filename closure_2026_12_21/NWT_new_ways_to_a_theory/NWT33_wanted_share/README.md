# NWT33: how to call `rows(keep, footing)`

```python
import sys; sys.path.insert(0, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT33_wanted_share")
import nwt33_lib as L
def keep(M200, r, kind): return 0.5          # kept share INSIDE radius r (kpc) of a counted lump of mass M200 (Msun)
R = L.rows(keep, "canonical"); print(L.show(R), R["failed"])
```

- **First, once** (caches are not committed): `python3 -B nwt33_lens_build.py` (2 minutes; writes the lens matrix into `cache/`). `nwt33_count.json` is committed.
- **keep(M200, r, kind)** gets numpy arrays of one common shape and returns an array of that shape, or a number. It is the enclosed share: kept mass inside r divided by the lump's own cold mass inside r, not a local density ratio. It may exceed 1 where the kept part has moved outwards past the lump's edge.
- **kind** is one of `disc` (SPARC), `milkyway`, `lens` (KiDS), `elliptical`, `group`, `cluster` (X-COP), `cluster_shear` (G13a). Redshifts the lumps are placed at: 0, 0, 0.3, 0, 0.02, 0.07, 0.3 (`ZT`).
- **The lump:** M200 comes from the count (galaxies: NWT28's budget from the baryon mass; groups and clusters: rank by hot gas, `nwt33_count.py`); its cold part is 5.41/6.41 of M200, NFW, Duffy concentration (`pars`), cut at R200 (G13a: 2 R200, the harness's habit). `L.lump(M200, r, z)` is that mass, `L.vesc(M200, kind)` its escape speed in km/s.
- **The model:** M(<r) = law(M_b(<r)) + keep x lump(<r); the law g^2/(a0 + g) = g_N reads baryons only and is on everywhere. `law=False` gives Newton on the baryons.
- **Options:** `b` = hydrostatic masses read a fraction b too low (graded: 0); `shear=False` skips G13a (40 to 75 s in the harness, cached by content); `mult` is MUTATE's factor.
- **Returned rows:** `G10a`, `G11a` (with `raw_D7` beside), `XCOP`, `groups_R2500`, `groups_R500` (beside), `G13a` (two h cells), `MW` (G12's published-curve word; met unless FAILS), and `failed`, the list of rows failed of the six that set the word. Each has `value`, `ok`, `excess`.
- `python3 -B nwt33_lib.py` is the test: keep = 0 and keep = 1 on both footings.
- `L.curve(family, "v" or "M", a, x0, n, p)` builds the curves of part B.

Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
