"""OPD1: how well does our estimate of the outside pull follow the true one? Two simulated universes, SND2's own skies. True pull at a disc = the smooth part from the galaxies' own true motions near it (Gaussian window of 4 Mpc/h, straight rule) plus the near part from the simulation's own halo masses within 16 Mpc/h (kernel softened at 0.3 Mpc/h less the window's own), its own halo left out if it is the master. Matter outside halos counts only in the smooth part. Estimated pull: OPD1's own recipe on the made-up catalogue.
Columns: for A20, M21, N21: slope of the true effect on the estimated one, alone and with crowding held; what wrong distances fake (amplitude), alone and held; what ordinary halos themselves show as an amplitude, alone and held (speeds and share of satellites as in KMP3W's forecast: um halo from its mass and top speed plus stars and gas at 1.5 optical radii, 0.09 of the satellites kept; tng top speed, 0.18 kept; distance errors in), all discs and then only lone ones: no heavier galaxy above 4e10 Msun of stars within 1 Mpc.
python3 -B -W ignore opd1_mock.py um|tng <first> <last> -> prints; _external_data/opd1/mock_<name>_<first>.npz"""
import os, sys; ME = os.path.dirname(os.path.abspath(__file__)); S2 = os.path.join(ME, "..", "..", "closure_2026_12_23", "SND2_discs_on_tested_distances"); src2 = open(S2 + "/snd2_mock.py").read(); head = src2[:src2.index("    i, j = np.clip(np.floor((mo[g] - 8.4)")]
sys.path.insert(0, ME); argv = list(sys.argv); import opd1_lib as O; sys.argv = argv; __file__ = S2 + "/snd2_mock.py"
tail = '''
    i, j = np.clip(np.floor((mo[g] - 8.4) / .2).astype(int), 0, 15), np.clip(np.floor((czd[g] * hh / .7 - 20) / 10).astype(int), 0, 9); have = np.histogram2d(mo[g], czd[g] * hh / .7, bins=[np.arange(8.4, 11.61, .2), np.arange(20, 121, 10)])[0]; w = (ed / np.maximum(have, 1))[i, j]; q = np.polyfit(czd[g], n, 2, w=w ** .5); y = np.log10(1 + np.maximum(n, 0) / np.maximum(np.polyval(q, czd[g]), .1))
    th = cen[g] | (rng.random(len(g)) < {"um": .09, "tng": .18}[NM]); wt = w * th; pk = rng.choice(len(g), 5000, replace=False, p=wt / wt.sum()); gi = g[pk]; y = y[pk]; D = out[.43][pk]; dl = np.log10(D) - np.log10(d[gi]); mm = mo[gi] + 2 * dl
    ks = np.flatnonzero(k); cg_ = S.groups(u[ks], cz[ks]); rs = 10 ** M.distance(u[ks], cg_, sig=300.); Mk = K[ks] - 5 * np.log10(rs) - 25; lm = np.where(deep[ks], 12.5, 11.5); ws = S.share(-19.) / S.share(np.minimum(lm - 5 * np.log10(rs) - 25, -19.)) * 10 ** (-.4 * (Mk - S.MS)) * (Mk < -19); R1 = R - 3; o = (rs < R1) & (ws > 0); Y, W_, ids = (u[ks] * rs[:, None])[o], ws[o], ks[o]; nb_ = W_.sum() / (4 / 3 * np.pi * R1 ** 3); RH = .3 * 2.775e11 * M.beta / .516
    def summed(X, Y, W, ids, own, soft, box=None):
        r = np.zeros((len(X), 3))
        for a in range(0, len(X), 100):
            dd = Y[None] - X[a:a + 100, None]
            if box: dd = (dd + box / 2) % box - box / 2
            t = W[None] / ((dd ** 2).sum(2) + soft ** 2) ** 1.5; t[ids[None] == own[a:a + 100, None]] = 0; r[a:a + 100] = np.einsum("ijk,ij->ik", dd, t)
        return r
    XX = u[gi] * D[:, None] * hh; est = O.UN * (O.G_ * RH * (summed(XX, Y, W_, ids, gi, O.SOFT) / nb_ + 4 / 3 * np.pi * XX) + 87.3 * M.vext)
    if NM == "um": mh_ = np.where(globals()["cen"], globals()["mh"], 0) * hh; vv = VMX
    else: mh_ = np.where(globals()["cen"], globals()["d_"]["Group_M_Crit200"].astype(float) * (1e10 if globals()["d_"]["Group_M_Crit200"].max() < 1e8 else 1), 0); vv = VMX
    hv = np.flatnonzero(mh_ > 1e10); LB = LL * hh; wrap = lambda q_: np.mod(q_ * hh + LB / 2, LB); from scipy.special import erf
    TV = cKDTree(wrap(p[mo > 9.5]), boxsize=LB * 1.0000001); VV = vel[mo > 9.5]; PV = wrap(p[mo > 9.5]); pd_ = wrap(p[gi]); vs4 = np.zeros((len(gi), 3))
    for a_, l_ in enumerate(TV.query_ball_point(pd_, 10.)):
        dx = (PV[l_] - pd_[a_] + LB / 2) % LB - LB / 2; wg = np.exp(-.5 * (dx ** 2).sum(1) / 16.); vs4[a_] = wg @ VV[l_] / max(wg.sum(), 1e-9)
    TH = cKDTree(wrap(p[hv]), boxsize=LB * 1.0000001); PH = wrap(p[hv]); near_ = np.zeros((len(gi), 3))
    for a_, l_ in enumerate(TH.query_ball_point(pd_, 16.)):
        l_ = np.array([q_ for q_ in l_ if hv[q_] != gi[a_]], int)
        if len(l_): dx = (PH[l_] - pd_[a_] + LB / 2) % LB - LB / 2; r2 = np.maximum((dx ** 2).sum(1), 1e-6); r_ = np.sqrt(r2); kk_ = 1 / (r2 + .09) ** 1.5 - (erf(r_ / 4 / 2 ** .5) / r_ - np.sqrt(2 / np.pi) / 4 * np.exp(-r2 / 32)) / r2; near_[a_] = (dx * (kk_ * mh_[hv][l_])[:, None]).sum(0)
    tru = O.UN * (87.3 * vs4 + O.G_ * near_)
    ES = {.7: est}
    for sf_ in (2., 4.): ES[sf_] = O.UN * (O.G_ * RH * (summed(XX, Y, W_, ids, gi, sf_) / nb_ + 4 / 3 * np.pi * XX) + 87.3 * M.vext)
    et, ee = np.linalg.norm(tru, axis=1), np.linalg.norm(est, axis=1); lh = np.interp(mm, [8.5, 9, 9.5, 10, 10.5, 11, 11.5], [.55, .3, 0, -.4, -.75, -1.1, -1.4]) + mm; md = np.median(ee); zz = lambda v: (v - v.mean()) / v.std(); l = zz(np.log10(D)); jj = np.floor((mm - 8) / .25).astype(int); N_ = np.stack([(jj == q_) * 1. for q_ in np.unique(jj)] + [(jj == q_) * (mm - mm[jj == q_].mean()) for q_ in np.unique(jj) if (jj == q_).sum() > 60] + [l, l * l, l ** 3], 1)
    cc = np.asarray(globals()["cen"])[gi]
    def reg(t, cols, use=None):
        A = np.c_[np.stack(cols, 1), N_]
        if use is not None: A, t = A[use], t[use]; A = A[:, (A != 0).any(0)]
        h_ = np.ones(len(t))
        for _ in range(8): b = np.linalg.lstsq(A * h_[:, None] ** .5, t * h_ ** .5, rcond=None)[0]; rr = t - A @ b; sc = 1.4826 * np.median(abs(rr)); h_ = np.minimum(1, 1.5 * sc / np.maximum(abs(rr), 1e-9))
        return b[0]
    if NM == "um": r26 = 10 ** np.polyval(LR, mo[gi]); vs_ = np.sqrt(nfwv(mh[gi], rv[gi], np.maximum(vv[gi], 1), 1.5 * r26)[0] ** 2 + vb2(mo[gi], 1.5 * r26, r26 / 3.8))
    else: vs_ = np.maximum(vv[gi], 1.)
    lv = np.log10(vs_) - .5 * dl; Tb = cKDTree(p[ks][mo[ks] > 10.6]); nb1 = Tb.query_ball_point(p[gi], 1.); mb2 = mo[ks][mo[ks] > 10.6]; pb = p[ks][mo[ks] > 10.6]; lone_ = np.array([not any(mb2[q_] > mo[gi[a_]] and np.abs(pb[q_] - p[gi[a_]]).sum() > 1e-3 for q_ in l_) for a_, l_ in enumerate(nb1)]); Bm = np.stack([(jj == q_) * 1. for q_ in np.unique(jj)] + [(jj == q_) * (mm - mm[jj == q_].mean()) for q_ in np.unique(jj)], 1); row = [np.median(et), np.median(ee), np.corrcoef(np.log10(et), np.log10(ee))[0, 1], np.log10(et).std(), np.log10(ee).std(), np.corrcoef(tru.ravel(), est.ravel())[0, 1]]
    lt_ = np.log10(vv[gi]); slope_ = np.polyfit(mm, lt_, 1)[0]
    for rn in ("A20", "M21", "N21"):
        r_, f_ = O.RULES[rn]; ef = lambda e: O.effect(r_, mm, lh, f_(e)); t0 = ef(np.full(len(ee), md)); te, tt = ef(ee) - t0, ef(et) - t0; row += [reg(tt, [te]), reg(tt, [te, y]), reg(-.5 * dl, [te]), reg(-.5 * dl, [te, y]), reg(lv, [te]), reg(lv, [te, y]), reg(lv, [te], lone_), reg(lv, [te, y], lone_)]
    cal = []
    for sf_, E_s in ES.items():
        e_s = np.linalg.norm(E_s, axis=1); m_s = np.median(e_s); ef = lambda e, m0: O.effect("c20", mm, lh, O.RULES["M21"][1](e)) - O.effect("c20", mm, lh, O.RULES["M21"][1](np.full(len(e), m0))); te, tt = ef(e_s, m_s), ef(et, m_s); Z = np.c_[N_, y]; oz = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]; cal += [reg(tt, [te, y]), np.corrcoef(oz(te), oz(tt))[0, 1], reg(lv, [te, y]), reg(lv, [te, y], lone_)]
    row += cal; print(NM, it, "M21, crowding held, softened at 0.7 / 2 / 4: true on est %.2f %.2f %.2f; r of the two %.2f %.2f %.2f; halos %+.2f %+.2f %+.2f; lone %+.2f %+.2f %+.2f" % tuple(cal[k_ + 4 * q_] for k_ in range(4) for q_ in range(3)), flush=True)
    res.append(row); print(NM, it, "true middle %.4f, estimated %.4f; logs r %.2f, spreads %.2f %.2f; arrows r %.2f" % tuple(row[:6]), "".join(f" | {n_} true on est %.2f / %.2f; fake %+.2f / %+.2f; halos %+.2f / %+.2f, lone %+.2f / %+.2f" % tuple(row[6 + 8 * i_:14 + 8 * i_]) for i_, n_ in enumerate(("A20", "M21", "N21"))), flush=True)
np.savez(X + f"/opd1/mock_{NM}_{FIRST}.npz", r=np.array(res))
'''
assert "big = mo > lim;" in head; head = head.replace("big = mo > lim;", "big = mo > lim; d_ = d; VMX = np.asarray(vm, float).copy();", 1)
exec(compile(head + tail, "m", "exec"))
