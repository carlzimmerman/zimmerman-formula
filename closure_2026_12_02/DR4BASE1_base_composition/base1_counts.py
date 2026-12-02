#!/usr/bin/env python3
"""DR4BASE1: what the DR4 base extract and the builder's first stages contain, against DR3. Counts only.

Reads the builder's cached stage files (stage_A / C / D / E) of the DR3 and DR4 extracts, read-only. It applies no
registered cut as a cut, builds no catalogue, reads no velocity and fits nothing: it counts stars and pairs by simple
properties so that the builder's run time and the size of the pool of eligible pairs can be understood before the
catalogue exists. Run from the repo root:  nice -n 15 python3 -I -B closure_2026_12_02/DR4BASE1_base_composition/base1_counts.py
kappa = 1/2 FITTED; footings never pooled; nothing here is a result or a verdict."""
import numpy as np

EXT = {"DR3": "real_research/data/widebinaries/dr3_extract/", "DR4": "real_research/data/widebinaries/dr4_extract/"}


def gal_b(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    ragp, decgp = np.radians(192.85948), np.radians(27.12825)
    return np.degrees(np.arcsin(np.sin(dec) * np.sin(decgp) + np.cos(dec) * np.cos(decgp) * np.cos(ra - ragp)))


for tag, D in EXT.items():
    A = np.load(D + "stage_A.npz")
    G = np.asarray(A["phot_g_mean_mag"], float); plx = np.asarray(A["parallax"], float); ple = np.asarray(A["parallax_error"], float)
    ru = np.asarray(A["ruwe"], float); pe = np.asarray(A["pmra_error"], float); pde = np.asarray(A["pmdec_error"], float)
    b = gal_b(np.asarray(A["ra"], float), np.asarray(A["dec"], float))
    n = len(G); nullru = ~np.isfinite(ru)
    print(f"--- {tag}: base stars {n:,}")
    print(f"  by G: < 17: {(G < 17).sum():,} ({100 * (G < 17).mean():.1f} %); 17-19: {((G >= 17) & (G < 19)).sum():,}; "
          f"19-20: {((G >= 19) & (G < 20)).sum():,}; > 20: {(G >= 20).sum():,} ({100 * (G >= 20).mean():.1f} %)")
    print(f"  ruwe NULL: {nullru.sum():,} ({100 * nullru.mean():.1f} %); pm error >= 1e9: {((pe >= 1e9) | (pde >= 1e9)).sum()} rows; "
          f"pm error > 5 mas/yr: {((pe > 5) | (pde > 5)).sum():,}; median pmra_error {np.nanmedian(pe):.3f}")
    good = (G < 17) & (plx > 4) & (plx / ple >= 40) & (np.abs(b) > 15)
    goodr = good & (ru < 1.4)
    print(f"  stars with |b| > 15, G < 17, parallax > 4, parallax S/N >= 40: {good.sum():,}; of those ruwe NULL: {(good & nullru).sum():,} "
          f"({100 * (good & nullru).sum() / good.sum():.1f} %); with ruwe < 1.4: {goodr.sum():,}")
    for st in ("C", "D"):
        Z = np.load(D + f"stage_{st}.npz"); a, bb, th = Z["a"], Z["b"], Z["th"]
        sep = 1000 / plx[a] * th / 1000.0
        both = goodr[a] & goodr[bb]; win = (sep >= 2) & (sep <= 30)
        print(f"  stage {st}: pairs {len(a):,}; with a ruwe-NULL star {(nullru[a] | nullru[bb]).sum():,} ({100 * (nullru[a] | nullru[bb]).mean():.1f} %); "
              f"closer than 4 arcsec {(th < 4).sum():,}; both stars pass the star-level conditions above with ruwe < 1.4: {both.sum():,}; of those at 2-30 kAU: {(both & win).sum():,}")
    E = np.load(D + "stage_E.npz"); ea, eb = E["a0"], E["b0"]
    tot = sum(len(E[f"a{r}"]) for r in range(30) if f"a{r}" in E.files)
    print(f"  stage E: chance pairs in realisation 0: {len(ea):,}; in all realisations: {tot:,}; realisation 0 with a ruwe-NULL star "
          f"{100 * (nullru[ea] | nullru[eb]).mean():.1f} %; with a star fainter than G 20: {100 * ((G[ea] >= 20) | (G[eb] >= 20)).mean():.1f} %; "
          f"median pmra_error of their stars {np.nanmedian(pe[np.concatenate([ea, eb])]):.3f} mas/yr")
    if tag == "DR4":
        idx = np.where((pe >= 1e9) | (pde >= 1e9))[0]
        C = np.load(D + "stage_C.npz")
        print(f"  the {len(idx)} rows with pm error 1e10: G {np.round(G[idx], 2).tolist()}; stage-C pairs containing one: {(np.isin(C['a'], idx) | np.isin(C['b'], idx)).sum()}")
