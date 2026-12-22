#!/usr/bin/env python3
"""NWT33 part A: controls, then the share of its counted cold lump each system wants with the law on baryons only and on everywhere (and, beside it, without the law).
    nice -n 10 python3 -B nwt33_map.py  -> nwt33_map.json / .out / MAP.tsv     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, numpy as np
import nwt33_lib as L, nwt33_emu as E
OUT, BAD, RES, TSV = [], [], dict(rows=[]), []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def ctl(n, ok, m): P(f"  {'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n])
SH = E.Shear(); FEET = L.FEET; P("NWT33 part A. Information only; footings never pooled; numbers canonical / alt\n\n== controls")
r0 = {f: L.rows(lambda M, r, t: 0.0, f) for f in FEET}; r1 = {f: L.rows(lambda M, r, t: 1.0, f) for f in FEET}
for f, a in zip(FEET, ((.0541, 127.03, .467499, 4.7588, .1286, 1393, .1151, 960), (.0537, 95.08, .434523, 3.9870, .1384, 1589, .1250, 1118))):
    q = r0[f]; ctl(f"keep 0 {f}", abs(q["G10a"]["value"] - a[0]) < 6e-5 and abs(q["G11a"]["value"] - a[1]) < .02 and abs(q["XCOP"]["value"] - a[2]) < 1e-3 and abs(q["G13a"]["value"][0] - a[3]) < 2e-3, L.show(q))
    e0 = L.T27.group_E(L.A0[f], 1e9, "none"); e1 = L.grp_E(lambda M, r, t: 0.0, f); ctl(f"groups {f}", max(abs(e0[k] - e1[k]) for k in e0) < 1e-9, "law alone equals NWT27's 20 groups"); ctl(f"Milky Way {f}", q["MW"]["word"] == "NOT DECIDED" and q["MW"]["against"] == ([] if f == "alt" else ["P2_V20: Monari, one radius", "P2_V20: Monari, curve"]), f"today's votes return: {q['MW']['word']}, against {q['MW']['against']}")
    old = L.rms_disc(L.GCOLD(1.0) * (1 - L.S_["Mb"] / L.S_["L"]), f); ok_ = L.krr(L.lens_vec(L.LUMPL * (1 - L.LMB / L.LL)[:, None], f)); ctl(f"NWT28's budget as written {f}", abs(old - a[4]) < 6e-5 and abs(ok_ / a[5] - 1) < 5e-4, f"G10a {old:.4f} against {a[4]}, G11a {ok_:.1f} against {a[5]}")
    q = r1[f]; ctl(f"keep 1 {f}", abs(q["G10a"]["value"] - a[6]) < 2.5e-4 and abs(q["G11a"]["value"] / a[7] - 1) < .1, f"{L.show(q)}   (reviewer {a[6]}, {a[7]} with his own projection)")
    w = L.milkyway(lambda M, r, t: 0.0, f, law=False)["V"]; RES.setdefault("V_newton", {})[f] = w
ctl("the Milky Way's baryon speed is the same from both footings", np.max(np.abs(np.array(RES["V_newton"]["canonical"]) - np.array(RES["V_newton"]["alt"]))) < 1.0, f"{np.round(RES['V_newton']['canonical'], 1).tolist()} / {np.round(RES['V_newton']['alt'], 1).tolist()} km/s at R0 and 20 kpc")
z = [E.J("lfx1_newton")["keys"][f]["h0672"]["G-OUT-M3"]["Z"] for f in FEET]; ctl("G13a, no law, LFX1's halo", abs(z[0] + 1.0923) < 2e-3, f"{z[0]:+.4f} / {z[1]:+.4f} against -1.0923")
for f in FEET: a, b = SH.Z(f, 1.0, 1.0), E.J("basis_s1.0_p1.0_law")["keys"][f]; ctl(f"parabola {f}", abs(a[0] - b["h0672"]["G-OUT-M3"]["Z"]) < 1e-6, f"share 1 returns the harness, {a[0]:+.3f}")
z = E.J("cutR200_law")["keys"]; P("  information: G13a at share 1 with the lump cut at R200 instead of 2 R200: " + " / ".join(f"{z[f]['h0672']['G-OUT-M3']['Z']:+.2f}" for f in FEET))
# ------------------------------------------------------------------ the map
rng = np.random.default_rng(33); ND = 1000; q3 = lambda v: [float(x) for x in np.nanpercentile(v, (50, 16, 84))]
def med(x, i): return np.nanmedian(np.take_along_axis(x, i, 0), 0)
def put(f, sysn, where, lM, kind, sh, cb, lawon, note=""):
    v = float(L.vesc(10 ** lM, kind)); RES["rows"].append(dict(foot=f, law=lawon, system=sysn, where=where, lgM200=lM, vesc=v, share=sh, cold_per_Mb=cb, note=note)); TSV.append("\t".join([f, "law" if lawon else "no law", sysn, where, f"{lM:.2f}", f"{v:.0f}", *(f"{x:.3f}" for x in sh), "" if cb is None else f"{cb:.2f}", note]))
    P(f"  [{f:9s}{'' if lawon else ', no law'}] {sysn:30s} {where:20s} lg M200 {lM:5.2f} v_esc {v:5.0f} | share {sh[0]:+.3f} [{sh[1]:+.3f}, {sh[2]:+.3f}]" + ("" if cb is None else f" | cold wanted {cb:+.2f} M_b") + (f" | {note}" if note else ""))
GX = L.GALS; EDG = (0, 9.5, 10.25, 10.75, 11.1, 20); lb = np.array([math.log10((.5 * q["meta"]["L36"] + 1.33 * q["meta"]["MHI"]) * 1e9) for q in GX])
def sparc(f, law):
    com = 10 ** rng.normal(0, .06, ND)
    for wh in ("half", "last"):
        A, Cb = np.full((len(GX), ND + 1), np.nan), np.full((len(GX), ND + 1), np.nan)
        for i, q in enumerate(GX):
            m = q["meta"]; k = len(q["R"]) - 1 if wh == "last" else int(np.argmin(abs(q["R"] - .5 * q["R"][-1]))); n = lambda s: np.r_[0.0, rng.normal(0, s, ND)]
            u = 10 ** n(.10) * np.r_[1, com]; gas = np.maximum(1 + n(.10), .3); d = np.maximum(1 + n(min(m["eD"] / m["D"], .3)), .3); inc = np.radians(np.clip(m["Inc"] + n(m["eInc"]), 15, 90)); vo = (q["Vobs"][k] + n(q["eV"][k])) * math.sin(math.radians(m["Inc"])) / np.sin(inc)
            v2 = np.sign(q["Vgas"][k]) * q["Vgas"][k] ** 2 * gas + u * (.5 * q["Vdisk"][k] ** 2 + .7 * q["Vbul"][k] ** 2); r = q["R"][k] * d; gb = np.maximum(v2, 0) * d * 1e6 / (r * L.KPC); go = (vo * 1e3) ** 2 / (r * L.KPC); Mb = (.5 * u * m["L36"] + 1.33 * gas * m["MHI"]) * 1e9 * d ** 2
            w = (go - (L.T10.f_law(gb, L.A0[f]) if law else gb)) * (r * L.KPC) ** 2 / L.G / L.MSUN; A[i] = w / L.lump(L.lump_gal(Mb), r); Cb[i] = w / Mb
        for a, b in zip(EDG[:-1], EDG[1:]):
            j = np.where((lb >= a) & (lb < b))[0]; I = np.c_[j, j[rng.integers(0, len(j), (len(j), ND))]]; x = med(A, I); lab = f"SPARC lg M_b {'below' if a == 0 else a} {'9.5' if a == 0 else ('up' if b == 20 else 'to ' + str(b))} ({len(j)})"; put(f, lab, f"{wh} point, {np.median([GX[i]['R'][-1] * (.5 if wh == 'half' else 1) for i in j]):.0f} kpc", float(np.median(np.log10(L.lump_gal(10 ** lb[j])))), "disc", [float(x[0]), *q3(x[1:])[1:]], float(np.median(Cb[j, 0])), law, f"galaxy to galaxy 16-84: {np.percentile(A[j, 0], 16):+.2f} to {np.percentile(A[j, 0], 84):+.2f}")
def mwrow(f, law):
    M = L.mw(); lm = L.lump_gal(M["Mb"]); V = np.array(r0[f]["MW"]["V"] if law else RES["V_newton"][f])
    for nm, c, r, v, e in (("Khoperskov V(R0)", 0, 8.122, 236.8, math.hypot(2.1, 3)), ("Monari V(20)", 1, 20.0, 217.9, math.hypot(2.8, 3)), ("Dillamore V(20)", 1, 20.0, 214.9, math.hypot(3.5, 3))):
        k = rng.integers(0, len(lm), ND); g = lambda v_, k_: (v_ ** 2 - V[k_, c] ** 2) * 1e6 * r * L.KPC / L.G / L.MSUN / L.lump(lm[k_], r); x = g(v + rng.normal(0, e, ND), k); k0 = len(lm) // 2; s = float(g(v, k0)); put(f, "Milky Way, " + nm, f"{r:.0f} kpc", math.log10(lm[k0]), "milkyway", [s, *q3(x)[1:]], s * float(L.lump(lm[k0], r)) / M["Mb"][k0], law)
def lensrow(f, law):
    dm = np.einsum("aik,ak->i", L.RESP[f], np.diff(L.COLDF * L.LUMPL, prepend=0.0, axis=1)); m0 = L.RESP[f + "0"][law]
    for b in range(4):
        lgm = float(np.sum([l * w[b] for l, w in zip(L.Z["lgl"], L.Z["WL"])]) / np.sum([w[b] for w in L.Z["WL"]])); lM = math.log10(float(L.lump_gal(10 ** lgm)))
        for wh, sel in (("0.08 to 2.6 Mpc", L.IX // 15 == b), ("inside 0.4 Mpc", (L.IX // 15 == b) & (np.asarray(L.RR)[L.IX % 15] < .4))):
            i = L.IX[sel]; Ci = np.linalg.inv(L.COV[np.ix_(i, i)]); w = dm[i] @ Ci @ dm[i]; s = [float(dm[i] @ Ci @ (k * L.DK - m0)[i] / w) for k in (1, .95, .9, .85)]; e = float(w ** -.5); c = float((L.DK - m0 - s[0] * dm)[i] @ Ci @ (L.DK - m0 - s[0] * dm)[i])
            put(f, f"lenses lg M_b {lgm:.2f}", wh, lM, "lens", [s[0], s[0] - e, s[0] + e], None, law, f"data 5/10/15 % lower: {s[1]:+.3f} {s[2]:+.3f} {s[3]:+.3f}; chi2 {c:.0f} on {len(i)}")
def elli(f, law):
    for n in (2, 4, 8):
        o, cb, lm = [], [], []
        for e in L.T27.EL: r = n * e["Re"]; u = np.r_[1.0, 10 ** rng.normal(0, .10, ND)]; M = L.lump_gal(e["Mbar"](1e9) * u); w = e["Mtot"](r) * np.r_[1, 1 + rng.normal(0, .1, ND)] - L.base(e["Mbar"](r) * u, r, f, law); o.append(w / L.lump(M, r)); cb.append(w[0] / e["Mbar"](r)); lm.append(math.log10(M[0]))
        o = np.array(o); I = np.c_[np.arange(len(o)), rng.integers(0, len(o), (len(o), ND))]; x = med(o, I); put(f, "X-ray ellipticals (7)", f"{n} R_e", float(np.median(lm)), "elliptical", [float(x[0]), *q3(x[1:])[1:]], float(np.median(cb)), law)
GERR = {d["name"]: d for d in L.T27.LOV}
def grprow(f, law):
    M = np.array([float(L.lump_hot(q["g5"])) for q in L.GRP]); cut = np.median(M)
    for r25 in (True, False):
        for lab, j in (("lighter half", np.where(M <= cut)[0]), ("heavier half", np.where(M > cut)[0])):
            T = {}
            for b in (0, .1, .2):
                o, cb = [], []
                for i in j:
                    q = L.GRP[i]; d = GERR[q["name"]]; k = "2500" if r25 else "500"; n = lambda s: np.r_[0.0, rng.normal(0, s, ND)]; Mo = (q["M25"] if r25 else q["M5"]) * np.maximum(1 + n(float(d["eM" + k]) / float(d["M" + k + "_1e13"])), .1) / (1 - b); g = (q["g25"] if r25 else q["g5"]) * np.maximum(1 + n(float(d["eMgas" + k]) / float(d["Mgas" + k + "_1e12"])), .2); s = np.r_[.75, rng.uniform(.5, 1.5, ND)]; r = q["R25"] if r25 else q["R5"]
                    Mb = g + s * L.T27.kvm(q["M5"]) if r25 else g + np.maximum(1, s) * L.T27.kvm(q["M5"]); w = Mo - L.base(Mb, r, f, law); o.append(w / L.lump(M[i], r, q["z"])); cb.append(w[0] / Mb[0])
                o = np.array(o); I = np.c_[np.arange(len(o)), rng.integers(0, len(o), (len(o), ND))]; x = med(o, I); T[b] = ([float(x[0]), *q3(x[1:])[1:]], float(np.median(cb)))
            put(f, f"groups, {lab} ({len(j)})", "R2500" if r25 else "R500", float(np.median(np.log10(M[j]))), "group", *T[0], law, f"bias 10 / 20 %: {T[.1][0][0]:+.3f} / {T[.2][0][0]:+.3f}")
def xrow(f, law):
    for x_ in (.1, .2, .3, .5, .7):
        pts = [p for p in L.XC if abs(p["r_kpc"] / L.XS[p["name"]]["R5"] - x_) < .03]; T = {}
        for b in (0, .1, .2):
            o, cb, lm = [], [], []
            for p in pts: q = L.XS[p["name"]]; M = float(L.lump_hot(q["g5"])); Mo = p["M_obs"] * np.r_[1, 1 + rng.normal(0, p["eM"] / p["M_obs"], ND)] / (1 - b); Mb = p["M_b"] * np.r_[1, 1 + rng.normal(0, .05, ND)]; w = Mo - L.base(Mb, p["r_kpc"], f, law); o.append(w / L.lump(M, p["r_kpc"], q["z"])); cb.append(w[0] / Mb[0]); lm.append(math.log10(M))
            o = np.array(o); I = np.c_[np.arange(len(o)), rng.integers(0, len(o), (len(o), ND))]; x = med(o, I); T[b] = ([float(x[0]), *q3(x[1:])[1:]], float(np.median(cb)))
        put(f, f"X-COP ({len(pts)})", f"{x_} R500", float(np.median(lm)), "cluster", *T[0], law, f"bias 10 / 20 %: {T[.1][0][0]:+.3f} / {T[.2][0][0]:+.3f}")
def g13row(f, law):
    s = np.linspace(-.5, 2, 2501)
    for t in (0, 1, 2):
        z = np.array([np.mean(SH.Z(f, v, 1.0, law, t)) for v in s]); at = lambda v: float(np.interp(-v, -z, s)); b = SH.B[f, "h0672"]; put(f, f"G13a clusters, {('light', 'middle', 'heavy (graded)')[t]} third", "outer shear bin", float(np.median(b["lM"][b["T"] == t])), "cluster_shear", [at(0), at(1), at(-1)], None, law, f"Z +-2 at {at(2):.3f}, {at(-2):.3f}")
for law in (True, False):
    P(f"\n== share of the counted cold lump wanted, {'law on baryons only, on everywhere' if law else 'NO LAW (Newton)'}")
    for f in FEET if law else FEET[:1]:
        for fn in (sparc, mwrow, lensrow, elli, grprow, xrow, g13row): fn(f, law)
P("\nError of the count itself, one factor per system, not folded in: galaxies 0.18 to 0.32 dex (NWT28, NWT28R); groups and clusters, spread of the variants of nwt33_count.out"); RES["controls_ok"] = not BAD; P(f"controls: {'ALL PASS' if not BAD else BAD}")
json.dump(RES, open(os.path.join(L.HERE, "nwt33_map.json"), "w"), indent=0, default=float); open(os.path.join(L.HERE, "nwt33_map.out"), "w").write("\n".join(OUT) + "\n"); open(os.path.join(L.HERE, "MAP.tsv"), "w").write("\t".join(("footing", "law", "system", "where", "lg_M200", "v_esc_kms", "share", "lo16", "hi84", "cold_per_Mb", "note")) + "\n" + "\n".join(TSV) + "\n"); sys.exit(1 if BAD else 0)
