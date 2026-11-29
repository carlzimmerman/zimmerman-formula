#!/usr/bin/env python3
"""NED5 post hoc diagnostics (AMENDMENT_A2.md; changes no label). The same code that produced
diag_key_field_vs_shell.txt / .json and diag_soft_annulus_and_coff_noise.txt in the session, kept as a file.
Usage (from this folder): nice -n 10 python3 ned5_diag.py <suffix>   -> diag_*<suffix>.txt
kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import sys
import math
import json
import numpy as np
sys.dont_write_bytecode = True
import ned5_shells as S

SUF = sys.argv[1] if len(sys.argv) > 1 else ""
G = S.G


def capture(f, lM, lxc, zkeep):
    cap = {}
    orig = S.snapshot

    def snap2(t, r, v, mass, soft, isd, ND, Mb, Mcore, cos, a0, gnew, A, flips, norb, turned):
        z = round(1 / cos.a_of_t(t) - 1, 2)
        if z in zkeep:
            cap[z] = dict(r=r.copy(), v=v.copy(), mass=mass.copy(), soft=soft.copy(), norb=norb.copy(), ND=ND, g=gnew.copy(),
                          A=A.copy(), Mb=Mb, Mcore=Mcore, fd=cos.fd, a0=a0)
        return orig(t, r, v, mass, soft, isd, ND, Mb, Mcore, cos, a0, gnew, A, flips, norb, turned)
    S.snapshot = snap2
    S.run(f, lM, zi=10.0, mode="graded", lxc=lxc)
    S.snapshot = orig
    return cap


def diag1():
    L = ["Diagnostic (POST HOC, AMENDMENT A2): the key read shell by shell (this lane) against the key read as a field (NED3/NED4's "
         "kernel-weighted mean orbit count), canonical, log M_b 11.0, start z 10, log10 X_c = -1.191, at z 0.3 and z 2.29. kappa = 1/2 FITTED."]
    cap = capture("canonical", 11.0, -1.191, (0.3, 2.29))
    rhoDE = S.rho_de_units("canonical")
    out = {}
    for z, c in sorted(cap.items()):
        ND = c["ND"]; rd = c["r"][:ND]; md = c["mass"][:ND]; no = c["norb"]; sd = c["soft"][:ND]
        rho = S.gas_density(c["r"][ND:], c["mass"][ND:])
        lrho = np.interp(np.log(rd), S.LCEN, np.log10(np.maximum(rho, 1e-300)))
        with np.errstate(divide="ignore"):
            lX_shell = 3 * np.log10(no) - (lrho - math.log10(rhoDE))
        rg = np.geomspace(1.0, 3000.0, 60)
        with np.errstate(all="ignore"):
            K = np.exp(-0.5 * ((np.log(rg)[:, None] - np.log(c["r"][ND:])[None, :]) / 0.1) ** 2)
            wg = K @ c["mass"][ND:]
            Nf = (K @ (c["mass"][ND:] * no)) / np.maximum(wg, 1e-300)
            rhog = np.interp(np.log(rg), S.LCEN, np.log10(np.maximum(rho, 1e-300)))
            lX_field = 3 * np.log10(Nf) - (rhog - math.log10(rhoDE))
        rows = []
        for i in range(0, 60, 5):
            sel = (rd >= rg[i] / 1.4) & (rd < rg[i] * 1.4)
            fs = float(md[sel & sd].sum() / md[sel].sum()) if sel.any() else None
            med = float(np.median(lX_shell[sel])) if sel.any() else None
            rows.append(dict(r_kpc=round(float(rg[i]), 1), field_lX=round(float(lX_field[i]), 2), field_soft=bool(lX_field[i] >= -1.191),
                             shell_median_lX=None if med is None else round(med, 2), shell_soft_fraction=None if fs is None else round(fs, 3),
                             median_orbits=None if not sel.any() else round(float(np.median(no[sel])), 2)))
        out[str(z)] = rows
        L.append(f"\nz {z}: radius | key as a field (NED4): log10 X, soft? | shell by shell: median log10 X, soft mass fraction | median orbits")
        for w in rows:
            L.append(f"  {w['r_kpc']:7.1f} kpc | {w['field_lX']:7.2f} {str(w['field_soft']):5s} | {w['shell_median_lX']} {w['shell_soft_fraction']} | {w['median_orbits']}")
    json.dump(out, open(f"diag_key_field_vs_shell{SUF}.json", "w"), indent=1)
    open(f"diag_key_field_vs_shell{SUF}.txt", "w").write("\n".join(L) + "\n")


def diag2():
    L = ["Diagnostics (POST HOC, AMENDMENT A2). kappa = 1/2 FITTED; not theory closed."]
    N4 = S.HERE.parent / "NED4_overdensity_reaudit" / "shells"
    L.append("\n(1) NED4's level noise L0 against L1, M_tot(<r) at z 0, 30-1000 kpc (C-OFF's line was L0-L1 at log M_b 10.5 canonical: max 5.38 %, median 0.55 %):")
    for f in ("canonical", "alt"):
        for lM in (10.0, 11.0):
            a, b = np.load(N4 / f"N2L0_{f}_M{lM:g}.npz"), np.load(N4 / f"N2L1_{f}_M{lM:g}.npz")
            rg = a["profile_r"]; sel = (rg >= 30) & (rg <= 1000)
            rel = np.abs(b["profile_Mtot"][sel] / a["profile_Mtot"][sel] - 1)
            L.append(f"  {f} log M_b {lM:g}: max {rel.max() * 100:.2f} %, median {np.median(rel) * 100:.2f} %")
    L.append("\n(2) the soft dust where it exists, z 0.3, graded centre, start z 10: per radial bin the soft mass fraction, the rms v_r / v_c and "
             "|A| / g of the soft dust, and soft charge against the law's halo mass in the bin")
    for f, lxc in (("canonical", -1.191), ("alt", -1.021)):
        for lM in (10.0, 11.0):
            c = capture(f, lM, lxc, (0.3,))[0.3]
            ND = c["ND"]; r = c["r"]; m = c["mass"]
            o = np.argsort(r); Mt = np.cumsum(m[o]) + c["Mcore"] + c["Mb"]
            isg = np.zeros(len(r), bool); isg[ND:] = True
            Mbar = np.cumsum(np.where(isg[o], m[o], 0)) + (1 - c["fd"]) * c["Mcore"] + c["Mb"]
            rd, vd, md, sd = r[:ND], c["v"][:ND], m[:ND], c["soft"][:ND]
            vc = np.sqrt(G * np.interp(rd, r[o], Mt) / rd)
            a0 = c["a0"]

            def mph(R):
                gN = G * np.interp(R, r[o], Mbar) / R ** 2
                return R * R * (0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0)) - gN) / G
            L.append(f"  {f} log M_b {lM:g}:")
            for lo, hi in ((3, 10), (10, 30), (30, 100), (100, 300), (300, 1000)):
                sel = (rd >= lo) & (rd < hi)
                ss = sel & sd
                if not sel.any():
                    continue
                fs = md[ss].sum() / md[sel].sum()
                rms = math.sqrt(np.sum(md[ss] * (vd[ss] / vc[ss]) ** 2) / md[ss].sum()) if ss.any() else float("nan")
                ag = np.sum(md[ss] * np.abs(c["A"][:ND][ss]) / np.abs(c["g"][:ND][ss])) / md[ss].sum() if ss.any() else float("nan")
                L.append(f"    {lo:4d}-{hi:4d} kpc: soft fraction {fs:.3f}; soft dust rms v_r/v_c {rms:.2f}, |A|/g {ag:.2e}; soft charge / law's halo in the bin "
                         f"{md[ss].sum() / (mph(hi) - mph(lo)):.3f}")
    open(f"diag_soft_annulus_and_coff_noise{SUF}.txt", "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    diag1()
    diag2()
