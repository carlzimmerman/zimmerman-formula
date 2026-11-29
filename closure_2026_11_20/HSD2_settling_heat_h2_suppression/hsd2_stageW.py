"""HSD2 stage W: energy budget per (M_h, z) cell, both footings (FROZEN_CRITERIA.md section 1).
Heating needed (constant-rate bisection and time-optimal clamp), settling energy, unbinding ceiling, brackets.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."""
import json, math, time
import hsd2_lib as L

log = L.Log(L.HERE / "hsd2_stageW.out")
log(L.NOTE); log("HSD2 stage W: heating needed vs settling energy, per cell")
BR = {"primary": {}, "Tfloor6000": dict(T_floor=6000.0), "nend1e6": dict(n_end=1e6), "gas_only": dict(gas_only=True),
      "chem_lo": dict(k4=0.65e-9), "chem_hi": dict(k4=5.0e-9), "xe0_1e-2": dict(xe0=1e-2)}
out = {"header": L.NOTE, "cells": {}}
for foot in L.FOOTS:
    cz = L.Cos(foot); out["cells"][foot] = []
    log(f"\n=== {foot}: R_c {cz.Rc:.4f}, f_b {cz.fb:.5f}, h {cz.h:.4f}, Om {cz.Om:.4f}, a0 {L.A0[foot]:.4e} m/s^2")
    for z in L.ZGRID:
        for M in L.MGRID:
            hp = cz.halo(M, z); t0 = time.time()
            c = dict(M=M, z=z, Tvir=hp["Tvir"], atomic=bool(hp["atomic"]), nH0=hp["nH0"], t_set_Myr=hp["t_set"] / (1e6 * L.YR),
                     sig_kms=math.sqrt(hp["sig2"]) / 1e5, sig_law_kms=math.sqrt(hp["sig_law2"][foot]) / 1e5,
                     Vflat_kms=hp["Vflat"][foot] / 1e5, Vvir_kms=math.sqrt(hp["Vvir2"]) / 1e5, rvir_pc=hp["rvir"] / 3.0857e18,
                     P1=hp["P1"], E1_perH_eV=hp["P1"] * hp["t_set"] / L.EV,
                     E2_over_E1=max(hp["sig2"] - hp["sig_law2"][foot], 0.0) / hp["sig2"])
            eu, Lmax, eb = L.eps_unbind(hp, hp["P1"])
            c.update(eps_unbind=eu, Lat_max_perH=Lmax, e_bind_eV=eb / L.EV,
                     eps_unbind_norad=eb / (hp["P1"] * hp["t_set"]))
            if hp["atomic"]:
                for bk, kw in BR.items():
                    kw = dict(kw); runkw = {k: kw.pop(k) for k in ("T_floor", "n_end") if k in kw}
                    h = L.Halo1Z(hp, **kw)
                    A, it = h.A_min(**runkw)
                    E, info = h.E_need(**runkw)
                    c[bk] = dict(A_min=A, iters=it, E_need_erg=E, E_need_eV=E / L.EV, Gmax=info["Gmax"],
                                 t_floor_Myr=None if info["t_floor"] is None else info["t_floor"] / (1e6 * L.YR),
                                 eps_min_rate=None if A is None else A / hp["P1"],
                                 eps_min_energy=E / (hp["P1"] * hp["t_set"]))
                    c[bk]["eps_min_fav"] = {str(int(Md)): E / (hp["P1"] * hp["t_set"] * L.DEEP * max(1.0, cz.fb * M / Md))
                                            for Md in (1e6, 1e5, 1e4)}
                p = c["primary"]
                log(f"z {z:5.1f} logM {math.log10(M):4.2f} T_vir {hp['Tvir']:8.0f} n0 {hp['nH0']:.2e} t_set {c['t_set_Myr']:6.2f} Myr "
                    f"E1 {c['E1_perH_eV']:.3e} eV/H | A_min {p['A_min']:.3e} erg/s/H eps_rate {p['eps_min_rate']:.3e} "
                    f"E_need {p['E_need_eV']:.3e} eV/H eps_E {p['eps_min_energy']:.3e} FAV(1e6/1e5/1e4) "
                    + " ".join(f"{v:.2e}" for v in p['eps_min_fav'].values())
                    + f" | eps_unbind {eu:.3e} (norad {c['eps_unbind_norad']:.3f}) ({time.time()-t0:.1f} s)")
            else:
                log(f"z {z:5.1f} logM {math.log10(M):4.2f} T_vir {hp['Tvir']:8.0f}: not atomic (not graded); eps_unbind {eu:.3e}")
            out["cells"][foot].append(c)
json.dump(out, open(L.HERE / "hsd2_stageW.json", "w"), indent=1)
log.close()
