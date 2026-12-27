"""SMD3 store: distances by SMD2's rule, then masses, sizes, tilt and what the law asks for at the last ring, one line per disc. Speeds go to a file of their own; none is printed.
Rule for distances: the disc's own, from stars, Cepheids, masers, surface brightness or a supernova, if good to 0.30 mag; else speed in the frame of the Local Group over 68.4. Errors: 0.05 (or the listed one if larger) measured, 0.28 below 2000 km/s seen from the Sun, 0.14 beyond.
nice python3 -W ignore -B smd3_store.py -> smd3_discs.csv (no speeds), smd3_distances.csv, _external_data/smd3/speeds.csv
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, csv, math; sys.dont_write_bytecode = True; sys.argv = sys.argv[:1]
H = os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0, os.path.join(H, "..", d)) for d in ("SMD2_wallaby_distances_mended", "SMD1_the_lag_in_small_discs")]
import smd1_store as R, smd2_contest as Q; np, L10, J, num = R.np, R.L10, R.J, R.num; REPO = R.REPO; SCALE = dict(lg=68.4, infall=73.3, map150=74.1)
CONE = ((187.08, 12.67, 957., 200., 10., 600., 2300.), (200., -44., 4380., 400., 10., 2600., 6600.), (202.5, -31., 13600., 85., 12., 10000., 16000.))      # Mould and others 2000: place, speed, pull, cone and range of speeds
BY_HAND = {"WALLABY J123407+023905": (14.1, "Cepheid", .17), "WALLABY J124508-002747": (14.68, "SNIa", .16)}      # not in Cosmicflows-4's lists used here: NGC 4527 (Saha and others 2001), NGC 4666 (Shappee and others 2016)
def infall(u, v):
    """SMD2's infall, with the rule it left out: inside a cluster's cone a galaxy takes the cluster's own speed"""
    lg = v + u @ Q.APEX_LG; o = lg.copy(); inside = np.full(len(v), np.nan)
    for ra, dec, va, fid, cone, lo, hi in CONE:
        c = u @ Q.M.unit(np.array([ra]), np.array([dec]))[0]; r = np.maximum(np.sqrt(lg ** 2 + va ** 2 - 2 * lg * va * c), 150.); o = o + fid * (c + (lg - va * c) / r * np.minimum(va / r, 5.)); k = (c > math.cos(math.radians(cone))) & (lg > lo) & (lg < hi) & ~np.isfinite(inside); inside[k] = va
    return np.where(np.isfinite(inside), inside, o) / 100
def main():
    E = os.path.join(REPO, "..", "_external_data", "wallaby_dr2"); K = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_kinematic_catalogue.csv")))}; S = {r["name"]: r for r in csv.DictReader(open(os.path.join(E, "wallaby_dr2_source_catalogue.csv")))}
    L = list(csv.DictReader(open(os.path.join(H, "smd3_light.csv")))); n = [g["name"] for g in L]; ra, dec, V = (np.array([float(S[a][k]) for a in n]) * f for k, f in (("ra", 1.), ("dec", 1.), ("dist_h", 70.))); U = Q.M.unit(ra, dec); F = Q.Flow(); d = dict(lg=np.array(F(U, V, "lg")) * 100 / SCALE["lg"], infall=infall(U, V) * 100 / SCALE["infall"], map150=np.array(F(U, V, "map150")) * 100 / SCALE["map150"]); c = Q.cf4(); sep = np.degrees(np.arccos(np.clip(U @ Q.M.unit(c["ra"], c["dec"]).T, -1, 1))) * 60
    w = csv.writer(open(os.path.join(H, "smd3_distances.csv"), "w")); w.writerow("name list v_sun D_table D_lg D_infall D_map150 D_measured kind error_mag D_used eD_used".split()); D, eD = [], []
    for i, a in enumerate(n):
        j = int(np.argmin(sep[i])); q = BY_HAND.get(a) or (c["D"][j], c["kind"][j], c["e"][j]) if a in BY_HAND or sep[i, j] < 1. and c["e"][j] <= .30 else None; D.append(q[0] if q else d["lg"][i]); eD.append(max(.05, .4605 * q[2]) if q else .28 if V[i] < 2000 else .14); w.writerow([a, "SMD3", "%.1f" % V[i], "%.4f" % (V[i] / 70)] + ["%.4f" % d[k][i] for k in ("lg", "infall", "map150")] + (["%.3f" % q[0], q[1], "%.2f" % q[2]] if q else [""] * 3) + ["%.4f" % D[-1], "%.3f" % eD[-1]])
        if q: print("measured: %s %.2f Mpc (%s), by speed %.2f" % (a, q[0], q[1], d["lg"][i]))
    DG = R.DG; f = DG.Field(out=50., dr=.03, dz=.006, qr=1.1, qz=1.12, nr=50, nz=5); X = os.path.join(REPO, "_external_data", "smd3"); W = csv.writer(open(os.path.join(H, "smd3_discs.csv"), "w")); Y = csv.writer(open(os.path.join(X, "speeds.csv"), "w")); W.writerow("set name log_m log_ms e_ms log_mg log_gas_over_stars D eD inc ei Rd r_last rings beam v2_stars v2_gas shape_canonical shape_alt image_ba gr note".split()); Y.writerow(["name", "V", "eV"]); m_ = 0
    for i, g in enumerate(L):
        a = g["name"]; k, s = K[a], S[a]
        if g["out"] or not g["fr"]: continue
        x = D[i]; kpc = x * 1e3 / 206264.8; lm = float(s["log_m_hi_corr"] or "nan"); lm = lm if lm == lm else float(s["log_m_hi"]); lm += 2 * math.log10(x / float(s["dist_h"])); ms = math.log10(.5 * 10 ** (J["fr"]["c0"] + J["fr"]["c1"] * (float(g["gr"]) - .6)) * float(g["fr"]) * x * x); r = num(k["Rad"]) * kpc; v = num(k["Vrot_model"]); ev = np.hypot(num(k["e_Vrot_model"]), num(k["e_Vrot_model_inc"])); hr, hs = num(k["Rad_SD"]) * kpc, num(k["SD_FO_model"]); q = np.isfinite(hs) & np.isfinite(hr)
        o = dict(log_ms=ms, log_mg=lm + math.log10(1.33), Rd=J["size"]["k"] * float(g["a50"]) * kpc, r=r[-1], prof=(hr[q], np.maximum(hs[q], 0) * 1.33e6)); st, gs, sh = R.dress(o, f); m = math.log10(10 ** ms + 10 ** o["log_mg"]); m_ += 1
        W.writerow(["W", a] + ["%.5g" % z for z in (m, ms, .15, o["log_mg"], o["log_mg"] - ms, x, eD[i], float(k["Inc_model"]), max(float(k["e_Inc_model"]), 4.), o["Rd"], r[-1], len(r), 30 * kpc, st, gs, *sh, float(g["ba"]), float(g["gr"]))] + [s["team_release"]]); Y.writerow([a, v[-1], max(ev[-1], .05 * v[-1], 3.3)])
    print(m_, "discs stored")
if __name__ == "__main__": main()
