"""BRC3 step 2: the bend of each disc from the pulls on its ordinary matter and on each layer of its cold halo. nice -n 10 python3 -W ignore -B brc3_bend.py -> BRC3_SCRATCH/bend3.npz, brc3_bend.out. Reads no measured warp.
SYN14's rings, halos from the disc paper, image step and live halo, all its own code, read only. New: the halo's layers may be pulled unequally. With U(r) = 3/r^2 times the integral of a(u) u^2 du the source of SYN14's halo equation, P = a_sys r, becomes P = a_sys r - U(r); then the forces still balance exactly (a surface term), and an even pull gives P = 0 and no bend.
Coefficients C[foot, slope, kind, disc, 1 + 7]: bend per pull [m/s^2] on the disc and on each layer. Kinds: 0 the push spread over the rings as the law spreads it (E, SYN14's table), 1 spread evenly (m), 2 even push and this energy's own grip: Newton, the halo, and T1's pull toward the disc's own centre.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, time
import brc3_lib as B, numpy as np
S14 = os.path.join(B.REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); HERE = B.HERE; ED = os.path.join(B.REPO, "_external_data", "syn14_warps"); OUT = []; BAD = 0
def say(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
def ck(ok, m):
    global BAD; say(("PASS " if ok else "FAIL ") + m); BAD += not ok
src = open(os.path.join(S14, "syn14_bend.py")).read(); a, b = src.index("from syn14_pull import *"), src.index('if __name__ == "__main__":'); body = src[a:b].replace('O = open(os.path.join(HERE, "syn14_bend.out"), "w")', "O = open(os.devnull, 'w')"); assert "devnull" in body
sys.path[:0] = [S14, os.path.join(S14, "..", "SYN12_unequal_fall_warps")]; g_ = {"__name__": "syn14", "__file__": os.path.join(S14, "syn14_bend.py")}; import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(compile("import os, sys, math\nimport numpy as np\n" + body, "syn14_bend", "exec"), g_)
Mb, Rd, M200, R200, rs, ops, gnfw, solve_banded, rr, B1, sg, WV, GM, NB = (g_[k] for k in ("Mb", "Rd", "M200", "R200", "rs", "ops", "gnfw", "solve_banded", "rr", "B1", "sg", "WV", "GM", "NB")); BN = np.load(ED + "/bend.npz"); ob = BN["ob"]; n = len(Mb)
def psi(r, Mc, rho, Mb_, Rd_, P_):
    """SYN14's live-halo equation with sources P_ [r, cases]; returns psi/r"""
    l = math.log(r[1] / r[0]); x = r / Rd_; Md = Mb_ * (1 - (1 + x) * np.exp(-x)); k = 4 * np.pi * np.gradient(rho, r) * r ** 4 / (Mc + Md); N = len(r); A = np.zeros((3, N)); b = k[:, None] * P_
    A[1] = -2 / l ** 2 - 2 - k; A[0, 2:] = 1 / l ** 2 + 0.5 / l; A[2, :-2] = 1 / l ** 2 - 0.5 / l; A[1, 0] = -1 / l - 1; A[0, 1] = 1 / l; b[0] = 0; A[1, -1] = 1 / l + 2; A[2, -2] = -1 / l; b[-1] = 0; return solve_banded((1, 1), A, b) / r[:, None]
def coef(i, foot, g, live=True):
    """bend per unit pull on [disc, layer 1..7], for the three kinds"""
    q = GM * Mb[i] / (Rd[i] * 1e-3) ** 2 / B.A0[foot]; t = ops(q); m, E = t[:NB], t[NB:2 * NB]; SN = t[2 * NB:2 * NB + NB * NB].reshape(NB, NB) * q; SL = t[2 * NB + NB * NB:].reshape(NB, NB) * q; SN, SL = (s - np.diag(s.sum(1)) for s in (SN, SL)); a0 = B.A0[foot]
    r, Mc, rho = gnfw(M200[i], R200[i], rs[i], g); R_ = rr * Rd[i]; Mr = np.interp(R_, r, Mc) / Mb[i]; f = Mc[-1] / (Mc[-1] + Mb[i]); nu = Mr * q / rr ** 3; Hm = np.einsum("ik,jk,k->ij", B1, B1, sg * nu)
    # layers: pull a(u) runs straight between the layers' median radii (in ln u), so hat functions carry it
    ul = 1.538 * np.sqrt(B.gauss(Mb[i])[1]); hat = np.stack([np.interp(np.log(r), np.log(ul), np.eye(7)[k]) for k in range(7)], 1); l = math.log(r[1] / r[0]); cum = lambda y: np.vstack([np.zeros((1, y.shape[1])), np.cumsum(.5 * (y[1:] + y[:-1]) * l, 0)]) + y[:1] / 3
    U = 3 / r[:, None] ** 2 * cum(hat * r[:, None] ** 3); U *= (r / U.sum(1))[:, None]; w = np.gradient(Mc, r) * np.gradient(r); w = w / w.sum(); sh = np.concatenate([[1 - f], f * (w @ hat)]); sh[1:] *= f / sh[1:].sum()                                          # share of each part in the fall of the whole
    P_ = r[:, None] * sh[None] - np.concatenate([np.zeros((len(r), 1)), U], 1); d = np.zeros(8); d[0] = 1
    if live: ps = psi(r, Mc, rho, Mb[i], Rd[i], P_); L_ = np.stack([(B1 * sg * np.interp(R_, r, ps[:, k])).sum(1) for k in range(8)], 1); ps0 = psi(r, Mc, rho, Mb[i], Rd[i], r[:, None]); u0 = (B1 * sg * np.interp(R_, r, ps0[:, 0])).sum(1); lam = f / (1 - f) / u0.sum()                     # SYN14's own scale: a halo lagging by one unit pulls the disc by M_c/M_b
    else: h1 = Hm.sum(1); L_ = 0; lam = 0
    bb = q * (1 - (1 + rr) * np.exp(-rr)) / rr ** 2; cc = q * Mr / rr ** 2; a1 = np.maximum(.5 * bb + np.sqrt(.25 * bb ** 2 + bb) - bb - cc, 0); K1 = np.einsum("ik,jk,k->ij", B1, B1, sg * a1 / rr); k1 = K1.sum(1); K1 = K1 - np.outer(k1, k1) / k1.sum() if k1.sum() > 0 else 0 * K1; h1 = Hm.sum(1); out = []
    for S, F in ((SN + SL, E), (SN + SL, m), (SN + K1, m)):
        rhs = F[:, None] * d[None] - m[:, None] * sh[None]                                                  # units of the pull; /a0 below
        if live: z = np.linalg.pinv(S + Hm - np.outer(h1, h1) / h1.sum()) @ (rhs - L_ * lam)
        else: z = np.linalg.solve(S + Hm, rhs)
        out.append(WV @ z / a0 * ob[i])
    return np.array(out), L_.sum(0) * lam - (d - sh) if live else None
if __name__ == "__main__":
    t0 = time.time(); say("BRC3 bends. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); C = np.zeros((2, 2, 3, n, 8)); res = np.zeros((2, 2, n, 8))
    for a, ft in enumerate(B.FEET):
        for b, g in enumerate((.5, 1.)):
            for i in range(n): C[a, b, :, i], res[a, b, i] = coef(i, ft, g)
            old = BN[f"{ft}|{g}|live"]; k = np.abs(old) > 0; d = np.abs(C[a, b, 0, :, 0] / old - 1)[k]; ck(np.percentile(d, 99) < .01, f"[{ft}, slope {g}] pull on the disc alone returns SYN14's live bend: difference 50, 99 per cent and worst {np.percentile(d, 50):.1e} {np.percentile(d, 99):.1e} {d.max():.1e}")
            e = np.abs(C[a, b, 1:].sum(-1)) / np.abs(C[a, b, 1:, :, 0]); ck(np.percentile(e, 99) < 1e-6, f"   an even pull bends nothing when it is spread evenly: sum over the disc's own part, 99 per cent {np.percentile(e, 99):.1e}, worst {e.max():.1e}")
            say(f"   forces out of balance (left to the halo's centre), 50 and 99 per cent of the largest layer: {np.percentile(np.abs(res[a, b]).max(1), [50, 99]).round(4)}; own grip over SYN14's bend, even push (16, 50, 84): {np.percentile(C[a, b, 2, :, 0] / C[a, b, 1, :, 0], [16, 50, 84]).round(2)}; even over law-shaped push {np.percentile(C[a, b, 1, :, 0] / C[a, b, 0, :, 0], [16, 50, 84]).round(2)}")
            say(f"   part of each layer in the bend, over the disc's own (medians): {np.median(C[a, b, 1, :, 1:] / C[a, b, 1, :, :1], 0).round(3)}")
    rg = np.array([[coef(i, "canonical", .5, False)[0][0, 0] / BN["canonical|0.5|rigid"][i]] for i in range(0, n, 80)]); ck(np.abs(rg - 1).max() < .01, f"a halo that is not live returns SYN14's rigid row, 50 discs: worst {np.abs(rg-1).max():.1e}")
    np.savez(os.path.join(B.SC, "bend3.npz"), C=C); say(f"[{time.time()-t0:.0f} s] " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); open(os.path.join(HERE, "brc3_bend.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
