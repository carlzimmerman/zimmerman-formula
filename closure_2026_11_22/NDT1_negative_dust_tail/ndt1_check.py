"""NDT1 independent SI check (no shared code with ndt1_numbers.py): for two cells, recompute in SI the T0 tail's dust density at R_s
(from div P of the slaved field g = G M_tot/r^2, K P = a0 g/(a0+g)) against the background, its sign of d N_dust/dr, the tail's total
dust charge, and the 100 kpc ratio. Inputs: R_s and S read from ndt1_numbers.json. nice -n 19 python3 -I -B ndt1_check.py OUT.json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json, math, sys, os
H = os.path.dirname(os.path.abspath(__file__)); N = json.load(open(os.path.join(H, "ndt1_numbers.json")))
G = 6.6743e-11; MSUN = 1.98892e30; KPC = 3.0857e19; MPC = 3.0857e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; OMD = {"canonical": 0.12094000633665247, "alt": 0.12092857774222121}
out = {}
for key in ("canonical|9.4|z0.0|k2|S1|T0", "alt|10.45|z0.3|k3|S1|T0"):
    c = N["cells"][key]; f = c["footing"]; a0 = A0[f]; Mb = 10 ** c["logMb"] * MSUN; Mt = Mb * (1 + c["S"]); Rs = c["R_s_kpc"] * KPC
    def Pr(r): g = G * Mt / r ** 2; return a0 * g / (a0 + g) / (4 * math.pi * G)          # P in kg/m^2 (K = 4 pi G)
    def divP(r, h=1e-5): return ((r * (1 + h)) ** 2 * Pr(r * (1 + h)) - (r * (1 - h)) ** 2 * Pr(r * (1 - h))) / (2 * h * r) / r ** 2
    Nd = -divP(Rs); Nbar = OMD[f] * 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G) * (1 + c["z"]) ** 3
    sgn = -divP(1.2 * Rs) > Nd                                                                 # N_dust rises outward?
    Rta = c["R_ta_kpc"] * KPC; Qtail = -(Rta ** 2 * Pr(Rta) - Rs ** 2 * Pr(Rs)) * 4 * math.pi / Mb
    r100 = 100 * KPC; gN = G * Mb / r100 ** 2; glaw = 0.5 * gN + math.sqrt(0.25 * gN ** 2 + a0 * gN)
    Mlaw = glaw * r100 ** 2 / G; ratio = min(Mlaw, Mt) / Mlaw
    out[key] = dict(Nd_over_Nbar_Rs=Nd / Nbar, lane=c["points"]["R_s"]["N_dust_over_Nbar"], Nd_rises_outward=bool(sgn),
                    tail_dust=Qtail, lane_tail=c["tail_dust_charge"], ratio100=ratio, lane_ratio100=c["Meff"]["100.0"]["model"] / c["Meff"]["100.0"]["law"])
    print(key, {k: (round(v, 5) if isinstance(v, float) else v) for k, v in out[key].items()})
json.dump(out, open(sys.argv[1], "w"), indent=1)
