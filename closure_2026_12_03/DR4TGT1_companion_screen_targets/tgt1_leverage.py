#!/usr/bin/env python3
"""DR4TGT1 leverage: how the error on the clean-pairs rise falls with N screened pairs (criteria FROZEN_CRITERIA.md, section 2).

MOCK SKIES ONLY.  DR4CP1's sky machinery (cp1_skies.setup / SR.conditioned_sky, importing DR4SX1 / DR4SR1 / DR4UX1 code) is
imported unchanged; the only addition is a wrapper around boost_add that records which pairs carry a companion in each sky's
final draw (CMP / BCMP), so that a screen of efficiency e can remove detected companion pairs.  The velocities used here are the
skies' synthetic ones; no statistic of any real pair's velocity is formed.  Pool membership comes from tgt1_select.py --mode pool.
  stage 1 (skies, one sample):  TGT1_SCR=.. TGT1_CAT_V=.. CP1_SCR=.. python3 -I -B tgt1_leverage.py --sky U
  stage 2 (analysis):           TGT1_SCR=.. python3 -I -B tgt1_leverage.py --analyse
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.environ.get("TGT1_SCR", "")
POOLS = ("G12", "G13", "G14", "G13_ruwe1.2")
ES = (0.0, 0.5, 0.8, 0.95)
HYPS = ("H0", "TP6_canonical", "TP6_alt", "CMP", "BCMP")
NSKY, SEED0, TAG = 100, 20261231000, 31
S_F = {"canonical": 0.026, "alt": 0.031}
EDGES2 = [0.3, 2.0, 30.0]


def sky(sample):
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CP1_clean_pairs_rise_test"))
    import cp1_skies as CS  # noqa: E402  (read-only)
    sys.path.pop(0)
    K, SR = CS.K, CS.SR
    if sample == "V":
        K.CAT["V"] = os.environ["TGT1_CAT_V"]
    cap = {}
    _cp1_boost = SR.boost_add

    def boost_add(h, c, pool, oi, cu, cx):
        if h in ("CMP", "BCMP") and len(cu) == SR.GL["n"]:
            cap["m"] = cu < c["prank"]
        return _cp1_boost(h, c, pool, oi, cu, cx)
    SR.boost_add = boost_add
    t0 = time.time()
    c, star, ex, _, _ = CS.setup(sample)
    del star
    GL = SR.GL
    skX, vtX = GL["skX"], GL["vtX"]
    mm2 = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < CS.wbp.VTCAP)]) for lo, hi in zip(EDGES2[:-1], EDGES2[1:])])
    P = np.load(os.path.join(SCR, "tgt1_pools.npz"))
    pools = {p: P[f"{sample}|{p}"] for p in POOLS}
    n = GL["n"]
    assert all(len(m) == n for m in pools.values())
    s = c["sep_kAU"]
    fc = {p: dict(close=float(c["prank"][m & (s < 2)].mean()), wide=float(c["prank"][m & (s >= 2)].mean()),
                  n_close=int((m & (s < 2)).sum()), n_wide=int((m & (s >= 2)).sum())) for p, m in pools.items()}
    out = {}
    print(f"setup {sample} {time.time() - t0:.0f} s", flush=True)
    for k in range(NSKY):
        sd = SEED0 + k
        base = SR.base_draws(sd)
        du = np.random.default_rng([sd, 777]).random(n)
        for h in HYPS:
            cap.clear()
            sk, vt, _ = SR.conditioned_sky(h, base, np.random.default_rng([sd, TAG, CS.ALLH.index(h)]))
            es = ES if h in ("CMP", "BCMP") else (0.0,)
            if h in ("CMP", "BCMP"):
                assert "m" in cap
            for p, m in pools.items():
                for e in es:
                    mk = m & ~(cap["m"] & (du < e)) if h in ("CMP", "BCMP") else m
                    out.setdefault(f"{p}|{h}|{e}", []).append(SR.rb_fast(sk, vt, mk, mm2, EDGES2))
        if (k + 1) % 10 == 0:
            print(f"  {k + 1}/{NSKY} ({time.time() - t0:.0f} s)", flush=True)
    np.savez(os.path.join(SCR, f"tgt1_sky_{sample}.npz"), **{k: np.array(v) for k, v in out.items()})
    json.dump(fc, open(os.path.join(SCR, f"tgt1_fc_{sample}.json"), "w"))
    print(f"done {time.time() - t0:.0f} s", flush=True)


def analyse():
    Z = {sm: np.load(os.path.join(SCR, f"tgt1_sky_{sm}.npz")) for sm in ("U", "V")}
    FC = {sm: json.load(open(os.path.join(SCR, f"tgt1_fc_{sm}.json"))) for sm in ("U", "V")}
    lines = []
    P = lambda x: (print(x, flush=True), lines.append(x))
    res = dict(pools={})
    P("DR4TGT1 leverage (mock skies only; coarse two-bin r_b 0.3-2 / 2-30 kAU; 100 skies per hypothesis per sample)")
    P("Delta R = rise - mean H0 rise; sigma from the SD over H0 skies; screen removes detected companion pairs with probability e")
    for p in POOLS:
        r = dict(samples={})
        for sm in ("U", "V"):
            z = Z[sm]; f = FC[sm][p]
            h0 = z[f"{p}|H0|0.0"]
            R0 = h0[:, 1] - h0[:, 0]
            ok = np.all(np.isfinite(h0), axis=1)
            mu0 = np.nanmean(R0)
            a2 = float(np.nanvar(h0[ok, 0], ddof=1) * f["n_close"]); b2 = float(np.nanvar(h0[ok, 1], ddof=1) * f["n_wide"])
            sig_full = float(np.nanstd(R0, ddof=1))
            dR = {}
            for h in ("TP6_canonical", "TP6_alt"):
                x = z[f"{p}|{h}|0.0"]; dR[h] = float(np.nanmean(x[:, 1] - x[:, 0]) - mu0)
            bias, bc, fr3 = {}, {}, {}
            for e in ES:
                x = z[f"{p}|CMP|{e}"]; bias[str(e)] = float(np.nanmean(x[:, 1] - x[:, 0]) - mu0)
                y = z[f"{p}|BCMP|{e}"]; dy = (y[:, 1] - y[:, 0]) - mu0
                bc[str(e)] = float(np.nanmean(dy)); fr3[str(e)] = int(np.sum(dy / sig_full >= 3))
            r["samples"][sm] = dict(n_close=f["n_close"], n_wide=f["n_wide"], fc_close=f["close"], fc_wide=f["wide"],
                                    a2=a2, b2=b2, sigma_full=sig_full, sigma_full_model=float(np.sqrt(a2 / f["n_close"] + b2 / f["n_wide"])),
                                    n_ok=int(ok.sum()), dR_TP6=dR, bias_CMP=bias, dR_BCMP=bc, BCMP_ge3sigma=fr3)
        # combination over samples (inverse variance at the full pool)
        w = {sm: 1 / r["samples"][sm]["sigma_full"] ** 2 for sm in ("U", "V")}
        W = sum(w.values())
        r["sigma_full_combined"] = float(W ** -0.5)
        r["bias_combined"] = {str(e): sum(w[sm] * r["samples"][sm]["bias_CMP"][str(e)] for sm in w) / W for e in ES}
        r["dR_TP6_combined"] = {h: sum(w[sm] * r["samples"][sm]["dR_TP6"][h] for sm in w) / W for h in ("TP6_canonical", "TP6_alt")}
        r["dR_BCMP_combined"] = {str(e): sum(w[sm] * r["samples"][sm]["dR_BCMP"][str(e)] for sm in w) / W for e in ES}
        # minimum N: sigma^2(N, x) = g(x) / N; samples share N_c, N_w in proportion to their pool counts
        nc = {sm: r["samples"][sm]["n_close"] for sm in w}; nw = {sm: r["samples"][sm]["n_wide"] for sm in w}
        pc = {sm: nc[sm] / sum(nc.values()) for sm in w}; qw = {sm: nw[sm] / sum(nw.values()) for sm in w}
        r["minN"] = {}
        for e in ES:
            best = None
            for x in np.arange(0.01, 1.0, 0.01):
                inv = 0.0
                for sm in w:
                    q = r["samples"][sm]
                    if pc[sm] == 0 or qw[sm] == 0:
                        continue
                    g = q["a2"] / (x * pc[sm] * (1 - e * q["fc_close"])) + q["b2"] / ((1 - x) * qw[sm] * (1 - e * q["fc_wide"]))
                    inv += 1 / g
                gx = 1 / inv
                if best is None or gx < best[1]:
                    best = (float(x), gx)
            x, gx = best
            for fo, S in S_F.items():
                Nt = 9 * gx / S ** 2
                Nc_, Nw_ = int(np.ceil(Nt * x)), int(np.ceil(Nt * (1 - x)))
                bias_ok = abs(r["bias_combined"][str(e)]) <= S / 3
                fits = Nc_ <= sum(nc.values()) and Nw_ <= sum(nw.values())
                word = ("no N suffices at this efficiency" if not bias_ok else
                        ("achievable within the pool" if fits else "not achievable within the pool"))
                r["minN"][f"{fo}|{e}"] = dict(N=int(Nc_ + Nw_), N_close=Nc_, N_wide=Nw_, x_close=x, bias_ok=bool(bias_ok),
                                              within_pool=bool(fits), word=word)
        # U alone (information)
        q = r["samples"]["U"]
        r["minN_U_alone"] = {}
        for e in ES:
            gs = [(q["a2"] / (x * (1 - e * q["fc_close"])) + q["b2"] / ((1 - x) * (1 - e * q["fc_wide"])), x) for x in np.arange(0.01, 1.0, 0.01)]
            gx, x = min(gs)
            for fo, S in S_F.items():
                Nt = 9 * gx / S ** 2
                r["minN_U_alone"][f"{fo}|{e}"] = dict(N_close=int(np.ceil(Nt * x)), N_wide=int(np.ceil(Nt * (1 - x))),
                                                     bias_ok=bool(abs(q["bias_CMP"][str(e)]) <= S / 3))
        res["pools"][p] = r
        P(f"\n== pool {p}: U close/wide {nc['U']}/{nw['U']}, V {nc['V']}/{nw['V']}; sigma_R(full pool) U {r['samples']['U']['sigma_full']:.4f}, "
          f"V {r['samples']['V']['sigma_full']:.4f}, combined {r['sigma_full_combined']:.4f}")
        P(f"   per-pair sd: U close {np.sqrt(q['a2']):.3f} wide {np.sqrt(q['b2']):.3f}; V close {np.sqrt(r['samples']['V']['a2']):.3f} wide {np.sqrt(r['samples']['V']['b2']):.3f}; "
          f"companion prob f_c U {q['fc_close']:.3f}/{q['fc_wide']:.3f} V {r['samples']['V']['fc_close']:.3f}/{r['samples']['V']['fc_wide']:.3f}")
        P(f"   pool's own TP6 rise in this statistic: can {r['dR_TP6_combined']['TP6_canonical']:+.4f}, alt {r['dR_TP6_combined']['TP6_alt']:+.4f}")
        P(f"   {'e':>5} {'CMP bias':>9} {'BCMP dR':>8} {'BCMP>=3s U/V':>13} | {'can: N (close/wide)':>24} {'word':<32} | {'alt: N (close/wide)':>24} word")
        for e in ES:
            mc, ma = r["minN"][f"canonical|{e}"], r["minN"][f"alt|{e}"]
            P(f"   {e:>5.2f} {r['bias_combined'][str(e)]:>+9.4f} {r['dR_BCMP_combined'][str(e)]:>+8.4f} "
              f"{r['samples']['U']['BCMP_ge3sigma'][str(e)]:>6}/{r['samples']['V']['BCMP_ge3sigma'][str(e)]:<6} | "
              f"{mc['N']:>8,d} ({mc['N_close']:>6,d}/{mc['N_wide']:>6,d}) {mc['word']:<32} | "
              f"{ma['N']:>8,d} ({ma['N_close']:>6,d}/{ma['N_wide']:>6,d}) {ma['word']}")
        P("   U alone (information): " + "; ".join(f"e {e}: can {r['minN_U_alone'][f'canonical|{e}']['N_close']:,d}/{r['minN_U_alone'][f'canonical|{e}']['N_wide']:,d}"
                                                   for e in ES))
    # per-pair variances for the ranking (pool G13)
    g = res["pools"]["G13"]["samples"]
    res["per_pair_var"] = {sm: dict(close=g[sm]["a2"], wide=g[sm]["b2"]) for sm in g}
    res["fc"] = {sm: dict(close=g[sm]["fc_close"], wide=g[sm]["fc_wide"]) for sm in g}
    res["settings"] = dict(nsky=NSKY, seed0=SEED0, tag=TAG, hyps=HYPS, screens=ES, S=S_F, edges=EDGES2)
    json.dump(res, open(os.path.join(HERE, "tgt1_leverage.json"), "w"), indent=1)
    open(os.path.join(HERE, "tgt1_leverage.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--sky"); ap.add_argument("--analyse", action="store_true")
    a = ap.parse_args()
    if a.sky:
        sky(a.sky)
    if a.analyse:
        analyse()
