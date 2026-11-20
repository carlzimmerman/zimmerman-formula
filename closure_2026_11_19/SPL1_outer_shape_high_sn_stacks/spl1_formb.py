#!/usr/bin/env python3
"""SPL1 form B wrapper: imports OCS1's predictor (closure_2026_11_19/OCS1_independent_outer_cluster_shear/ocs1_formb.py,
read only; it exec's the record's F1 / X2 / X73 / X30 / ZN1 / ZN3 code verbatim) and repeats the body of its formb_profile,
also returning the projected Sigma(R) (for miscentring) and the baryons-only (Newton-on-baryons) twin.
Route E: Newtonian lensing of baryons + cold dark energy share. "fs" mode: the cluster prediction does not take the footing,
so one profile serves canonical (a0 9.3603e-11) and alt (1.132e-10). kappa = 1/2 and X FITTED; cold dark energy, never a particle."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "OCS1_independent_outer_cluster_shear"))
import ocs1_formb as F
NS, MSUN, MPC, KG_PC2, RM = F.NS, F.MSUN, F.MPC, F.KG_PC2, F.RM
def profiles(Mg500_msun, R500_mpc, z, fstar, rule=False):
    """returns RF [Mpc], dict(B=(Sig, DS), N=(Sig, DS)) in M_sun/pc^2 physical; B = baryons + cold share, N = baryons only."""
    NS["FSTAR_INJ"] = fstar
    Mb, Mbt = NS["_gc2_ext"](Mg500_msun, R500_mpc, z, Mg500_msun * MSUN * (1 + fstar) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z)
    pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500_mpc)
    f = F.cold_fn(pp, z, rule); out = {}
    for k, Mt in (("B", Mb + f(RM)), ("N", Mb)):
        rho = np.gradient(Mt, RM) / (4 * np.pi * RM ** 2)
        Sig = NS["project_floor"](rho); ds = NS["dsig_from_sig"](Sig) / KG_PC2
        out[k] = (np.asarray(Sig) / KG_PC2, np.asarray(ds))
    return NS["RF"].copy(), out
qd = F.qd
