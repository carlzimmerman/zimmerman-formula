"""HSD2 reported brackets (never graded): how the stage-W brackets and the E2 accounting move the smallest eps_min at
each level against the K3 ceilings. kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."""
import json, math
import hsd2_lib as L

log = L.Log(L.HERE / "hsd2_brackets.out")
log(L.NOTE); log("HSD2 brackets (reported only)")
W = json.load(open(L.HERE / "hsd2_stageW.json")); Rz = json.load(open(L.HERE / "hsd2_results.json"))
out = {"header": L.NOTE}
for foot in L.FOOTS:
    k3a = Rz["footings"][foot]["K3"]["K3a"]; k3b = Rz["footings"][foot]["K3"]["K3b"]
    cells = [c for c in W["cells"][foot] if c["atomic"]]
    log(f"\n{foot}: K3a ceiling {k3a:.5f} (RATE / ENERGY), K3b ceiling {k3b:.5f} (FAV)")
    out[foot] = {}
    for bk in ("primary", "Tfloor6000", "nend1e6", "gas_only", "chem_lo", "chem_hi", "xe0_1e-2"):
        r = [c[bk]["eps_min_rate"] for c in cells if c[bk]["eps_min_rate"]]
        e = [c[bk]["eps_min_energy"] for c in cells]
        f6 = [c[bk]["eps_min_fav"]["1000000"] for c in cells]
        f4 = [c[bk]["eps_min_fav"]["10000"] for c in cells]
        out[foot][bk] = dict(rate=min(r), energy=min(e), fav1e6=min(f6), fav1e4=min(f4))
        log(f"  {bk:10s}: min eps_min RATE {min(r):.3e} (x{min(r)/k3a:.1f} the K3a ceiling), ENERGY {min(e):.3e}, "
            f"FAV1e6 {min(f6):.3e} ({'below' if min(f6) <= k3b else 'ABOVE'} K3b), FAV1e4 {min(f4):.3e}")
    # E2 accounting: only the excess over the law's standing state is released
    rr = []
    for c in cells:
        f = c["E2_over_E1"]
        rr.append((c["primary"]["eps_min_rate"] / f if f > 0 else float("inf"), c["z"], math.log10(c["M"]), f))
    rr.sort()
    n0 = sum(1 for c in cells if c["E2_over_E1"] == 0)
    log(f"  E2 (excess over the law only): {n0} of {len(cells)} atomic cells release nothing (sigma_law >= sigma_vir); "
        f"smallest RATE eps_min {rr[0][0]:.3f} at z {rr[0][1]} logM {rr[0][2]:.2f} (E2/E1 {rr[0][3]:.2f})")
    out[foot]["E2"] = dict(n_zero=n0, n_cells=len(cells), best=rr[0])
    # the time-optimal heat needed, per H, against the thermal energy of 8000 K gas
    En = [c["primary"]["E_need_eV"] for c in cells]
    log(f"  E_need (time-optimal, to 1e4 cm^-3): {min(En):.1f}-{max(En):.1f} eV per H = "
        f"{min(En)/(1.5*L.KB*8000*(1+L.Y_HE)/L.EV):.0f}-{max(En)/(1.5*L.KB*8000*(1+L.Y_HE)/L.EV):.0f} x the thermal energy at 8000 K; "
        f"A_min {min(c['primary']['A_min'] for c in cells):.3e}-{max(c['primary']['A_min'] for c in cells):.3e} erg/s per H")
json.dump(out, open(L.HERE / "hsd2_brackets.json", "w"), indent=1, default=float)
log.close()
