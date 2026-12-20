# LIP2 DEPARTURES (append-only; each entry written before the number it affects)

## D1 (2026-12-20, before any run of lip2.py): the three mutation runs go first

Criteria section 8 orders the graded run before the mutations. The mutations are run first instead, M3, then M2, then
M1, so that a fault in the script shows before the one graded run and not during it. No mutation run grades Li's
data: M3 stops after the machinery controls, and M1 and M2 replace the data vector by a model before anything is
graded. They do show how far apart the models are in chi^2 on Li's covariance, which is not a reading of the data.
Nothing else changes. Seen so far beyond the criteria's list: the keys of Li's `fits/halo_models.json` (it holds a
`clean1` entry), the first two rows of `tables/nfwsis.csv` (LOW and MID: slope and fitted log M200c 12.06 and 12.20)
and `tables/samples.csv` (lens counts).

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing.
