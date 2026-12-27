"""SPS3 second program: HMcode-2020 (mead2020_feedback) nonlinear P(k,z) on a grid of sigma8 x logT_AGN.
Also the no-feedback mead2020 at sigma8 0.811 for check K4. Units: k [1/Mpc], P [Mpc^3]. Writes r2_camb_grid.npz."""
import os, time
import numpy as np
import camb

H0, OMBH2, OMCH2, NS, MNU = 67.36, 0.02237, 0.1200, 0.965, 0.06
K = np.geomspace(1e-4, 100.0, 320)
Z = np.concatenate([np.linspace(0.0, 1.0, 41), np.linspace(1.05, 4.0, 60)])
S8GRID = np.round(np.arange(0.20, 0.9601, 0.04), 3)
TGRID = np.array([7.3, 7.5, 7.7, 7.9, 8.1, 8.3])


def pars_for(As, model, logT=None):
    p = camb.CAMBparams()
    p.set_cosmology(H0=H0, ombh2=OMBH2, omch2=OMCH2, mnu=MNU, omk=0.0)
    p.InitPower.set_params(As=As, ns=NS)
    p.set_matter_power(redshifts=[0.0], kmax=120.0)
    p.NonLinear = camb.model.NonLinear_both
    if logT is None:
        p.NonLinearModel.set_params(halofit_version=model)
    else:
        p.NonLinearModel.set_params(halofit_version=model, HMCode_logT_AGN=logT)
    return p


def pk(As, model, logT=None):
    p = pars_for(As, model, logT)
    PK = camb.get_matter_power_interpolator(p, nonlinear=True, hubble_units=False, k_hunit=False,
                                            kmax=120.0, zmax=4.05, var1="delta_tot", var2="delta_tot")
    return PK.P(Z, K)


def main():
    t = time.time()
    As0 = 2.1e-9
    p = pars_for(As0, "mead2020")
    p.set_matter_power(redshifts=[0.0], kmax=10.0)
    r = camb.get_results(p)
    s80 = r.get_sigma8_0()
    print("sigma8 at As0:", s80)
    P = np.zeros((len(S8GRID), len(TGRID), len(Z), len(K)))
    for i, s8 in enumerate(S8GRID):
        As = As0 * (s8 / s80) ** 2
        for j, T in enumerate(TGRID):
            P[i, j] = pk(As, "mead2020_feedback", T)
        print(i, s8, time.time() - t, flush=True)
    Pnofb = pk(As0 * (0.811 / s80) ** 2, "mead2020")
    # linear for reference
    here = os.path.dirname(os.path.abspath(__file__))
    np.savez(os.path.join(here, "r2_camb_grid.npz"), K=K, Z=Z, S8=S8GRID, T=TGRID, P=P, Pnofb=Pnofb, s80=s80, As0=As0)
    print("done", time.time() - t)


if __name__ == "__main__":
    main()
