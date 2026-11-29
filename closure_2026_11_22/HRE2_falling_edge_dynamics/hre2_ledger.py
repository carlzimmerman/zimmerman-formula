"""HRE2 energy ledger summary (POST HOC readout of the frozen run outputs). Usage: python3 -I -B hre2_ledger.py > hre2_ledger.out
Units M_b v_f^2. Values at the last sample before or at the solvability edge. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
for g in ("A1", "A1N400", "A2", "B1", "B1N400", "B0", "A1_eta005"):
    R = json.load(open(os.path.join(HERE, f"hre2_shells_{g}.json")))["rows"]
    for o in R:
        s = [x for x in o["samples"] if o["t_clip"] is None or x["t"] <= o["t_clip"]] or o["samples"][:1]
        l = s[-1]; e = o["E0"]; dK, dP, dW = l["KE"] - e["KE"], l["PE"] - e["PE"], l["EW"] - e["EW"]
        print(f"{g:9s} {o['footing'][:5]} k{o['k']} {o['logMb']:5.2f} t {(l['t'] - o['t_start']) * o['t_unit_Gyr']:.3f} Gyr | dKE {dK:+7.2f} dPE {dP:+7.2f} dE_W {dW:+7.2f} "
              f"E_inj {l['Einj']:+6.2f} | residual {dK + dP + dW - l['Einj']:+.3f} | released (-dPE-dE_W) {-dP - dW:+6.2f} | KE/|PE0| {l['KE'] / abs(e['PE']):.3f} | R_e/R_k {l['Re'] / l['Rk']:.2f} R90/R_k {l['R90'] / l['Rk']:.2f}")
