"""RFS1: the map's speeds against true speeds in two simulated universes, and the dependence on speed that distance errors alone would fake (discs that obey one scale exactly). The skies are SND2's own (same seeds, same map-making).
python3 -B -W ignore rfs1_mock.py um|tng <first> <last> -> _external_data/rfs1/mock_<name>_<first>.npz"""
import os, sys; ME = os.path.dirname(os.path.abspath(__file__)); S2 = os.path.join(ME, "..", "SND2_discs_on_tested_distances"); src2 = open(S2 + "/snd2_mock.py").read(); head = src2[:src2.index("    i, j = np.clip(np.floor((mo[g] - 8.4)")]; __file__ = S2 + "/snd2_mock.py"
tail = '''
    i, j = np.clip(np.floor((mo[g] - 8.4) / .2).astype(int), 0, 15), np.clip(np.floor((czd[g] * hh / .7 - 20) / 10).astype(int), 0, 9); have = np.histogram2d(mo[g], czd[g] * hh / .7, bins=[np.arange(8.4, 11.61, .2), np.arange(20, 121, 10)])[0]; w = (ed / np.maximum(have, 1))[i, j]; q = np.polyfit(czd[g], n, 2, w=w ** .5); y = np.log10(1 + np.maximum(n, 0) / np.maximum(np.polyval(q, czd[g]), .1)); lt = np.log10(d[g]); D = out[.43]; dl = np.log10(D) - lt; mm = mo[g] + 2 * dl
    XX = u[g] * D[:, None] * hh; vm = np.stack([M.beta * M.at(M.v[a], XX) + M.vext[a] for a in range(3)], 1); xm = (vm ** 2).sum(1) / 3.6e5; vt = vel[g]; xt = (vt ** 2).sum(1) / 3.6e5; cut = np.quantile(xt, .98); xt_ = np.minimum(xt, cut)
    def reg(t, cols): zz = lambda v: (v - v.mean()) / v.std(); l = zz(np.log10(D)); jj = np.floor((mm - 8) / .25).astype(int); A = np.stack(cols + [(jj == q_) * 1. for q_ in np.unique(jj)] + [l, l * l, l ** 3], 1); return np.linalg.lstsq(A * w[:, None] ** .5, t * w ** .5, rcond=None)[0][:len(cols)]
    a1, a2, f1 = reg(xt, [xm, y]), reg(xt_, [xm, y]), reg(-2.3 * dl, [xm, y]); row = [a1[0], a2[0], f1[0], f1[1], np.corrcoef(xm, xt_)[0, 1], np.sqrt(np.average(xm, weights=w)) * 600, np.sqrt(np.average(xt_, weights=w)) * 600, xm.std(), xt_.std()]; res.append(row); print(NM, it, "true x on map x %.2f (fast 2 per cent held back %.2f); fake b %+.4f, fake q %+.4f; r %.2f; rms speed map %.0f true %.0f; spread of x %.2f %.2f" % tuple(row), flush=True)
np.savez(X + f"/rfs1/mock_{NM}_{FIRST}.npz", r=np.array(res))
'''
exec(compile(head + tail, "m", "exec"))
