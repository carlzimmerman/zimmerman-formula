"""NDT1 grade: words per footing from ndt1_derive.json and ndt1_numbers.json (+ _MT2), FROZEN_CRITERIA.md sections 2-8, A1.
  nice -n 19 python3 -I -B ndt1_grade.py ndt1_grade.json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json, sys, os
H = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(H, "ndt1_derive.json"))); N = json.load(open(os.path.join(H, "ndt1_numbers.json")))
M2 = json.load(open(os.path.join(H, "ndt1_numbers_MT2.json")))
L = []
def P(s): print(s, flush=True); L.append(s)
out = {"criteria_sha256": N["criteria_sha256"]}
ka = dict(KA1=D["checks"]["KA1_QX17_K5"]["zero"], KA2=N["KA"]["KA2"]["pass_"], KA3=N["KA"]["KA3"]["pass_"], KA4=N["KA"]["KA4"]["pass_"],
          KA5=N["KA"]["KA5"]["pass_"], KA6_as_frozen=D["KA6_as_frozen_pass"], KA6_corrected_posthoc=D["checks"]["KA6_s0_jeans"]["zero"])
out["KA"] = ka; P("Known answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
n1 = all(D["checks"][c]["zero"] for c in ("C1_direct_variation_TQ_16_components", "C3_rho_total", "C3_p_r", "C3_p_t"))
neg = all(D["checks"][c]["zero"] for c in ("C2_rhoK_closed", "C2_rhoK_plus_pK"))
out["N1"] = dict(word="GRAVITATES AS THE TOTAL CHARGE N" if n1 else "GRAVITATES OTHERWISE",
                 meaning="NEGATIVE ENERGY DENSITY OF THE K SECTOR (Q < 1)" if neg else "SIGN OF (Q-1) ONLY")
P(f"N1: {out['N1']['word']}; negative charge = {out['N1']['meaning']}")
for f in ("canonical", "alt"):
    C = {k: v for k, v in N["cells"].items() if k.startswith(f + "|") and not v.get("empty")}
    T0 = {k: v for k, v in C.items() if k.endswith("|S1|T0")}; T1 = {k: v for k, v in C.items() if k.endswith("|S1|T1")}
    allT0 = {k: v for k, v in C.items() if k.endswith("|T0")}
    RA_any = any(v["RA"]["exists"] for v in C.values())
    RT_T0 = all(any(v["RT"][d]["exists"] for d in v["RT"]) for v in T0.values())
    mu_rt = [v["RT"]["0.1"]["mu_K_per_Mpc_min"] for v in T0.values()] + [v["RT"]["0.1"]["mu_K_per_Mpc_max"] for v in T0.values()]
    ec_tot = all(v["EC"][m][c] for v in allT0.values() for m in ("m_out", "tuned_0.1") if v["EC"][m] for c in ("WEC", "NEC_r", "NEC_t"))
    ec_dec = all(v["EC"][m]["DEC"] for v in allT0.values() for m in ("m_out", "tuned_0.1") if v["EC"][m])
    ec_sec = all(v["EC"][m]["SEC"] for v in allT0.values() for m in ("m_out", "tuned_0.1") if v["EC"][m])
    kneg = all((not v["EC"]["m_out"]["K_WEC"]) and (not v["EC"]["m_out"]["K_NEC"]) for v in allT0.values())
    decw = min(v["EC"]["m_out"]["DEC_worst"] for v in allT0.values())
    t0_neutral = all(v["stability"]["omega2_identically_zero"] for v in allT0.values())
    t1_tg = [v["stability"]["t_grow_Gyr_m_out"] for v in T1.values() if v["stability"]["t_grow_Gyr_m_out"]]
    mt3 = all(v["stability"]["MT3_unstable"] for v in allT0.values()); mt3t = [v["stability"]["MT3_dust_alone_t_grow_Gyr_at_Rs"] for v in allT0.values()]
    join_ok = all(v["Meff_ta"]["model"] > 0 for v in C.values()); joins = [v["join_layer"] for v in T0.values()]
    mt1 = all(v["MT1"]["T0_min_Ndust_negative"] and v["MT1"]["rel"] <= 1e-6 for v in allT0.values())
    H9s = N["H9_summary"][f"{f}|S1"]; H9m2 = M2["H9_summary"][f"{f}|S1"]
    kid = {k: v for k, v in N["KiDS"].items() if k.startswith(f + "|z0.3") and "|S1|T0" in k}
    kid1 = {k: v for k, v in N["KiDS"].items() if k.startswith(f + "|z0.3") and "|S1|T1" in k}
    n3c = "NOT STATIC (ACTION AS WRITTEN)" if not RA_any else "STATIC (ACTION)"
    n3a = "TOTAL PASSES WEC AND NEC" if ec_tot else "TOTAL FAILS WEC/NEC"
    n3b = "NO VERDICT (KA6 as frozen fails, A1)"
    n3b_ph = "NEUTRAL (T0: omega^2 = 0 identically)" if t0_neutral else "see cells"
    n3d = "JOIN IS AN HRE1 EDGE" if join_ok else "JOIN NOT AN EDGE"
    if not ec_tot: lane = "NEGATIVE ENERGY, INADMISSIBLE"
    elif n3c.startswith("NOT STATIC") or join_ok: lane = "NOT STATIC"
    else: lane = "ADMISSIBLE STATIC HALO"
    amount = f"AMOUNT REASON {H9s['amount_100']} AT 100 kpc (min {H9s['min100_T0']:.3f})"
    d2 = "REOPENED" if (lane.startswith("ADMISSIBLE") and H9s["amount_100"] == "LIFTED") else f"ALREADY CLOSED (by physics: {n3c}; {n3d}; amount reason {H9s['amount_100'].lower()} at 100 kpc, stands at 300 kpc)"
    r = dict(lane=lane, D2=d2, N2_RA=n3c, N2_RT=("EXISTS WITH TUNED mu_K" if RT_T0 else "NO TUNED SOLUTION"), RT_mu_range_per_Mpc=[min(mu_rt), max(mu_rt)],
             N3a=n3a, DEC_all=ec_dec, SEC_all=ec_sec, DEC_worst=decw, K_sector_negative_energy=kneg, N3b=n3b, N3b_posthoc=n3b_ph,
             T1_t_grow_Gyr=[min(t1_tg), max(t1_tg)] if t1_tg else None, N3d=n3d, join_layers=[min(joins), max(joins)],
             tail_dust=[min(v["tail_dust_charge"] for v in T0.values()), max(v["tail_dust_charge"] for v in T0.values())],
             Nd_over_Nbar_Rs=[min(v["points"]["R_s"]["N_dust_over_Nbar"] for v in T0.values()), max(v["points"]["R_s"]["N_dust_over_Nbar"] for v in T0.values())],
             Nd_over_Nbar_rta=[min(v["points"]["r_ta"]["N_dust_over_Nbar"] for v in T0.values()), max(v["points"]["r_ta"]["N_dust_over_Nbar"] for v in T0.values())],
             Q_minus_1_Rs=[min(v["points"]["R_s"]["N_dust_over_Nbar"] * v["Qbar_minus_1"] for v in T0.values()), max(v["points"]["R_s"]["N_dust_over_Nbar"] * v["Qbar_minus_1"] for v in T0.values())],
             Qbar_minus_1=[min(v["Qbar_minus_1"] for v in T0.values()), max(v["Qbar_minus_1"] for v in T0.values())],
             Meff100=[min(v["Meff"]["100.0"]["model"] / v["Meff"]["100.0"]["law"] for v in T0.values()), max(v["Meff"]["100.0"]["model"] / v["Meff"]["100.0"]["law"] for v in T0.values())],
             Meff_ta=[min(v["Meff_ta"]["model"] / v["Meff_ta"]["law"] for v in T0.values()), max(v["Meff_ta"]["model"] / v["Meff_ta"]["law"] for v in T0.values())],
             Gamma_stiff_max=max(v["RA"]["Gamma_stiff"][1] for v in C.values()),
             amount=amount, amount_300=f"{H9s['amount_300']} (min {H9s['min300_T0']:.3f})", H9_T1=[H9s["min100_T1"], H9s["min300_T1"]], H9_radius=H9s["R_s_over_R_fold_z03"],
             KiDS_T0=[(k, v["status"], round(v["max_abs"], 3), v["n_over"]) for k, v in kid.items()], KiDS_T1=[(k, v["status"], round(v["max_abs"], 3), v["n_over"]) for k, v in kid1.items()],
             MT1=("BITES" if mt1 else "DOES NOT BITE"), MT2=("BITES" if (H9s["amount_100"] == "LIFTED" and H9m2["amount_100"] == "STANDS") else f"DOES NOT BITE AS FROZEN (main already STANDS; ratio {H9s['min100_T0']:.3f} -> {H9m2['min100_T0']:.3f}; S3 {N['H9_summary'][f + '|S3']['amount_100']} -> {M2['H9_summary'][f + '|S3']['amount_100']})"),
             MT3=("BITES (POST HOC reading; t_grow %.2f-%.2f Gyr)" % (min(mt3t), max(mt3t))) if mt3 else "DOES NOT BITE")
    out[f] = r
    P(f"[{f}] LANE: {lane}")
    for k, v in r.items():
        if k != "lane": P(f"   {k}: {v}")
json.dump(dict(out, log=L), open(sys.argv[1], "w"), indent=1, default=str)
