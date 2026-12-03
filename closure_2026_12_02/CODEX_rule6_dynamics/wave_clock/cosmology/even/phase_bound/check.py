"""Two independent all-initial-state mass bounds for the homogeneous orientation-even action."""
import argparse
import hashlib
import json
from pathlib import Path

from mpmath import iv, mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
FITS = ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"
KINETIC = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
STANDING = HERE.parents[2] / "even_frame/standing_wave/results.json"


def numbers(ctx, fit, kinetic, friedmann_factor):
    n, sqrt, log = ctx.mpf, ctx.sqrt, ctx.ln
    h100 = 100/n("299792.458")
    ev_mpc = n("1.973269804e-7")/n("3.085677581491367e22")
    rad = 3*h100**2*n("2.47e-5")*(1+n(".2271")*n("3.046"))
    gamma = n(friedmann_factor)
    assert 0 < gamma and gamma <= 1
    hr = sqrt(gamma*rad/3)
    excursion_speed = sqrt(6/gamma)
    ab = 1/(1+n("1e5")/(n("8.617333262e-5")*n("2.7255")))
    af = 1/n(1101)
    i0, b0 = [3*h100**2*n(fit[k]) for k in ("oc", "ob")]
    qs = 1+1/sqrt(n(kinetic["lam"]))
    kmax = 2*n(kinetic["mu"])**2/n(kinetic["lam"])
    lmax = 3*(h100*n(fit["h"]))**2
    c0 = (1-n(".05")*qs**2)/2
    eb = i0/ab**3+n(".067")*rad/ab**4
    ef = n("1.001")*i0/af**3
    fb = (i0/ab**3)/sqrt(2*n("1.05")*eb)
    ff = sqrt(ef/c0)
    free = sqrt(2*eb)*ab**2/hr
    cutoff = (fb-ff)/(excursion_speed*log(af/ab))*ev_mpc
    def endpoint(mass_ev, c, with_virial):
        m = mass_ev/ev_mpc
        a = sqrt(c*hr/m)
        assert ab < a and a < af
        early = (1-n("1.0501")*qs**2*c**2/20)*fb-free*m
        if not with_virial:
            return early-ff-excursion_speed*m*log(af/a)
        d = 1-3*n(".35")/(2*sqrt(2*c0))
        z = af**3*(ef+n("1.13")*kmax)
        late = sqrt(z/(c0*a**3))/d
        return early-late
    h = n(".35")
    c = n(3)
    mlo = n("2.4e-24")/ev_mpc
    d = 1-3*h/(2*sqrt(2*c0))
    z = af**3*(ef+n("1.13")*kmax)
    boot_slack = h*h-1/c**2-(b0+z/d**2)/(3*(c*hr)**n("1.5")*sqrt(mlo))-lmax/(3*mlo**2)
    recomb_slack = h-sqrt((rad/af**4+b0/af**3+ef+lmax)/3)/mlo
    remainder_factor = 1+n(".05")*qs**2*(1+sqrt(n(2)))/(2-qs)
    assert remainder_factor < n("1.13") and n("2.4e-24") < cutoff
    assert 0 < boot_slack and 0 < recomb_slack
    # Positive margins at the highest mass imply positive margins throughout
    # the interval, because the early lower bound falls and both late bounds rise.
    for method, high, coast in [(False,"4.65e-24",".75"),(True,"5.70e-23","3")]:
        assert endpoint(n("2.4e-24"),n(coast),method) > 0
        assert endpoint(n(high),n(coast),method) > 0
    return dict(raw_excursion_floor=cutoff, virial_bootstrap_slack=boot_slack,
                recombination_H_over_m_slack=recomb_slack, upper_virial_remainder_factor=remainder_factor,
                excursion_gap_at_4p65=endpoint(n("4.65e-24"),n(".75"),False),
                virial_gap_at_57=endpoint(n("5.70e-23"),n(3),True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    fits, kinetics = [json.loads(p.read_text(), parse_float=str) for p in (FITS, KINETIC)]
    shell = json.loads(STANDING.read_text())["footings"]
    mp.dps, iv.dps = 60, 55
    rows = {}
    for foot in ("canonical","alt"):
        inputs = fits[foot]["best_B2"], kinetics["footings"][foot]["D0"]
        out = {}
        for name, gamma in (("original","1"),("regulated_fixed_densities","0.99999998")):
            central = numbers(mp,*inputs,gamma)
            enclosure = numbers(iv,*inputs,gamma)
            row = {}
            for key, value in central.items():
                assert iv.mpf(mp.nstr(value,59)) in enclosure[key]
                row[key] = mp.nstr(value,20)
            out[name] = row
        ceiling = shell[foot]["largest_allowed_mass_eV"]
        assert ceiling < 4.08e-24 < 4.65e-24 < 5.70e-23
        out.update(galaxy_cells=shell[foot]["count"],largest_galaxy_mass_eV=ceiling,
                   simple_conservative_floor_eV="4.65e-24",virial_conservative_floor_eV="5.70e-23")
        rows[foot] = out
    sources=[FITS,KINETIC,STANDING,Path(__file__).resolve()]
    result=dict(footings=rows,interval_decimal_precision=iv.dps,
                input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    args.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
