"""Measure galaxy-scale mass and acceleration in the existing D0 spherical collapse."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn

from evolution import G, evolve

RADII = (1., 3., 10., 30., 100., 300.)
HERE = Path(__file__).resolve().parent


def sample_profiles(footing, seed, cells):
    profiles = {}

    def at_guard(event, a, clock, rb, db, rc, dc):
        if not event.startswith("J="):
            return
        cb = 4*np.pi/3 * clock.cos.rhob0/a**3
        cc = 4*np.pi/3 * clock.cos.nbar0/a**3
        mode_root = brentq(lambda z: spherical_jn(1, z), 4., 5.)
        x = clock.X
        envelope = np.where(x<seed, spherical_jn(1, mode_root*x/seed), 0.)
        baryon_mass = 4*np.pi*clock.cos.rhob0*(x**3/3 + 4*x**2*seed/mode_root*envelope)
        contrast = dc - cc*rc**3
        inside = np.flatnonzero(contrast[1:]>=0) + 1
        outer = inside[-1]
        # Recover the edge with a scalar root finder in physical radius.
        edge = brentq(lambda r: np.interp(r**3, rc**3, dc)-cc*r**3,
                      rc[outer], rc[outer+1])

        def measure(r):
            v = r**3
            mb = np.interp(v, rb**3, db)
            mc = np.interp(v, rc**3, dc)
            pol = np.interp(v, rc**3, clock.flux)
            # Independent reconstruction with conserved shell masses on this same mesh.
            gross_b = np.interp(v, rb**3, baryon_mass)
            gross_c = np.interp(v, rc**3, clock.mass)
            assert abs(gross_b-cb*v-mb) < 2e-12 * max(gross_b, 1.)
            assert abs(gross_c-cc*v-mc) < 2e-12 * max(gross_c, 1.)
            assert mb > 0.
            gb = G*mb/r**2
            glaw = (gb + np.sqrt(gb**2+4*clock.a0*gb))/2
            required = mb*clock.a0/glaw
            assert abs((mb+required)*G/r**2/glaw-1)<2e-14
            bfaces = int(rb.searchsorted(r, side="right")-1)
            cfaces = int(rc.searchsorted(r, side="right")-1)
            return dict(r_kpc=r, baryon_excess=mb, cold_excess=mc, polarization=pol,
                        cold_required=required, cold_share=mc/required,
                        polar_share=pol/required, total_force_fraction=G*(mb+mc)/r**2/glaw,
                        cold_faces=cfaces, baryon_faces=bfaces,
                        resolved=bfaces>=8 and cfaces>=8)

        profiles[event] = dict(z=1/a-1, edge=measure(edge),
                               samples=[measure(r) for r in RADII if r<=edge])

    run = evolve(footing, seed, 4., cells, 4*cells, 4, at_guard)
    for history in run["history"]:
        if history["event"] not in profiles:
            continue
        ours = profiles[history["event"]]["edge"]
        ref = history["nonlinear_edge"]
        for key, source in (("r_kpc", "r_physical_kpc"),
                            ("baryon_excess", "baryon_excess_solar"),
                            ("cold_excess", "excess_solar"), ("polarization", "polar_solar"),
                            ("total_force_fraction", "total_peculiar_over_galaxy_law")):
            assert abs(ours[key]/ref[source] - 1.) < 1e-11
    assert len(profiles)==3
    return dict(footing=footing, seed_kpc=seed, cells_per_seed=cells, guards=profiles)


if __name__ == "__main__":
    result = [sample_profiles(footing, seed, cells)
              for footing in ("canonical", "alt")
              for seed in (200., 2000.)
              for cells in (96, 192, 384)]
    output_dir = HERE/"radial_run"
    output_dir.mkdir(exist_ok=True)
    with (output_dir/"profiles.json").open("w") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
