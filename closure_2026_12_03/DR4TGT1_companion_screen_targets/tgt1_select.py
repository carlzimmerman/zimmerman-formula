#!/usr/bin/env python3
"""DR4TGT1 selection: clean, bright pool, counts, ranking and the target list (criteria FROZEN_CRITERIA.md).

Planning product, information only.  NON-VELOCITY COLUMNS ONLY: every pair and star column passes through a guard that raises
on any velocity-like name (asserted; twin TWk checks it raises).  No relative velocity, proper-motion difference, vtilde or r_b
of any real pair is read or formed.
  caffeinate -i nice -n 17 python3 -I -B tgt1_select.py --mode pool   (counts + pool membership for the leverage step)
  caffeinate -i nice -n 17 python3 -I -B tgt1_select.py --mode list   (ranking, list, twins; needs tgt1_leverage.json)
Env TGT1_SCR = scratch dir (pool membership npz, twin inputs); TGT1_CAT_V = DR4UX1's ux1_sample_V.csv (hash-checked).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, math, os, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network disabled in DR4TGT1")


socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc"))
import cs1_field as CF  # noqa: E402  (read-only)
sys.path.pop(0)

SCR = os.environ.get("TGT1_SCR", "")
CAT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv"),
       "V": os.environ.get("TGT1_CAT_V", "")}
SHA = {"U": "d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199",
       "V": "f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3"}
STAGEA = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz"),
          "V": os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/stage_A.npz")}
TABLES = {"U": os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc/cs1_field_250pc_tables.npz"),
          "V": os.path.join(ROOT, "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/cs1_field_shell_tables.npz")}
EDGES12 = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
GLIMS = (12.0, 13.0, 14.0)
G_LIM = 13.0
THETA = 4.0
PHI = {"N": 28.8, "S": -29.3}
EPOCHS, T0, TMIN, OVH = 3, 15.0, 3.0, 5.0
E_RANK = 0.80
NSEED = 5
NMAX = 2000

FORBID_EXACT = {"v_perp_kms", "pmra", "pmdec", "radial_velocity", "radial_velocity_error", "vtilde", "r_b", "dmu", "delta_mu", "n_rv"}
FORBID_SUB = ("pm", "vel", "v_perp", "vt", "rv")
PAIR_COLS = ("sep_kAU", "d_pc", "source_id1", "source_id2", "theta_arcsec", "ruwe_max")
STAR_COLS = ("source_id", "ra", "dec", "parallax", "phot_g_mean_mag", "bp_rp", "ruwe")


def forbidden(k):
    k = k.lower()
    return k in FORBID_EXACT or any(f in k for f in FORBID_SUB)


class Guard:
    """read-only mapping that refuses any velocity-like key."""
    def __init__(self, src, name):
        self.src, self.name = src, name

    def __getitem__(self, k):
        if forbidden(k):
            raise KeyError(f"DR4TGT1 key guard: velocity-like column '{k}' refused ({self.name})")
        return self.src[k]


for k in PAIR_COLS + STAR_COLS:
    assert not forbidden(k), k


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rel(p):
    return os.path.relpath(p, ROOT) if p.startswith(ROOT) else "<scratch>/" + os.path.basename(p)


def read_pairs(path):
    """only PAIR_COLS are taken from the CSV; other columns are never parsed into memory."""
    with open(path, newline="") as f:
        rd = csv.reader(f)
        hdr = next(rd)
        G = Guard({h: i for i, h in enumerate(hdr)}, os.path.basename(path))
        idx = [G[k] for k in PAIR_COLS]
        rows = [[r[i] for i in idx] for r in rd]
    out = {}
    for j, k in enumerate(PAIR_COLS):
        col = [r[j] for r in rows]
        out[k] = np.array([int(x) for x in col]) if k.startswith("source_id") else np.array([float(x) for x in col])
    return Guard(out, "pairs")


def load(sample, cat=None, stagea=None, check_sha=True):
    cat = cat or CAT[sample]; stagea = stagea or STAGEA[sample]
    if check_sha:
        assert sha256(cat) == SHA[sample], f"sample {sample} hash mismatch"
    P = read_pairs(cat)
    S = Guard(np.load(stagea), "stage_A")
    sid = np.asarray(S["source_id"]); o_ = np.argsort(sid)
    star = {}
    for t in ("1", "2"):
        x = P["source_id" + t]
        k = o_[np.searchsorted(sid[o_], x)]
        assert np.all(sid[k] == x)
        for f in STAR_COLS[1:]:
            star[f + t] = np.asarray(S[f], float)[k]
    T = CF.load_tables(TABLES[sample])
    q2 = {}
    for t in ("1", "2"):
        p = star["parallax" + t]; Gm = star["phot_g_mean_mag" + t]; col = star["bp_rp" + t]
        _, _, iD, _ = CF.raw_bins(Gm, col, 1000.0 / p, T["drange"])
        MG = Gm + 5 * np.log10(p / 100.0)
        rq, _ = CF.ridge_lookup(T["ridge"], MG, col, iD, star["ra" + t], star["dec" + t])
        q2[t] = np.isfinite(rq) & (MG >= rq - CF.OVERLUM)
    s = P["sep_kAU"]
    inr = (s >= 0.3) & (s < 30.0)
    redge = float(np.quantile(P["ruwe_max"][inr], 1 / 3))
    d = dict(sample=sample, s=s, d=P["d_pc"], th=P["theta_arcsec"], sid1=P["source_id1"], sid2=P["source_id2"],
             ruwe_max=P["ruwe_max"], q2=q2["1"] & q2["2"], redge=redge, **star)
    d["Gf"] = np.fmax(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    bright1 = star["phot_g_mean_mag1"] <= star["phot_g_mean_mag2"]
    d["dec_b"] = np.where(bright1, star["dec1"], star["dec2"])
    d["hemi"] = np.where(d["dec_b"] >= 0, "N", "S")
    d["inr"] = inr
    return d


def pool_mask(d, glim=G_LIM, ruwe="tercile"):
    rmax = np.fmax(d["ruwe1"], d["ruwe2"])
    rok = (rmax <= d["redge"]) if ruwe == "tercile" else (rmax < 1.2)
    return d["inr"] & (d["Gf"] <= glim) & rok & (d["th"] > THETA) & d["q2"]


def cost(d):
    X = 1.0 / np.cos(np.radians(np.abs(d["dec_b"] - np.where(d["hemi"] == "N", PHI["N"], PHI["S"]))))
    t = lambda G: np.maximum(TMIN, T0 * 10 ** (0.4 * (G - 12.0))) + OVH
    return EPOCHS * X * (t(d["phot_g_mean_mag1"]) + t(d["phot_g_mean_mag2"])), X


def counts(D):
    out = {}
    for name, kw in (("G12", dict(glim=12.0)), ("G13", dict(glim=13.0)), ("G14", dict(glim=14.0)),
                     ("G13_ruwe1.2", dict(glim=13.0, ruwe="lt1.2"))):
        r = {}
        for sm, d in D.items():
            m = pool_mask(d, **kw)
            cl = m & (d["s"] < 2.0); wd = m & (d["s"] >= 2.0)
            r[sm] = dict(close=int(cl.sum()), wide=int(wd.sum()),
                         close_N=int((cl & (d["hemi"] == "N")).sum()), close_S=int((cl & (d["hemi"] == "S")).sum()),
                         wide_N=int((wd & (d["hemi"] == "N")).sum()), wide_S=int((wd & (d["hemi"] == "S")).sum()),
                         bins12=np.histogram(d["s"][m], EDGES12)[0].tolist())
        out[name] = r
    return out


def rank(D, lev):
    """greedy precision gain per unit cost over the queues (sample x bin)."""
    Q = {}
    for sm, d in D.items():
        m = pool_mask(d)
        c, X = cost(d)
        d["cost"], d["X"] = c, X
        for b, mb in (("close", d["s"] < 2.0), ("wide", d["s"] >= 2.0)):
            ii = np.where(m & mb)[0]
            ii = ii[np.lexsort((d["sid1"][ii], c[ii]))]
            Q[(sm, b)] = list(ii)
    var = {(sm, b): lev["per_pair_var"][sm][b] * 1.0 / (1 - E_RANK * lev["fc"][sm][b]) for sm in D for b in ("close", "wide")}
    n = {k: 0 for k in Q}; order = []
    for k in Q:                                   # each queue starts with its NSEED cheapest pairs
        for _ in range(min(NSEED, len(Q[k]))):
            order.append((k[0], k[1], Q[k][n[k]])); n[k] += 1

    def prec(nn):
        p = 0.0
        for sm in D:
            nc, nw = nn[(sm, "close")], nn[(sm, "wide")]
            if nc > 0 and nw > 0:
                p += 1.0 / (var[(sm, "close")] / nc + var[(sm, "wide")] / nw)
        return p
    while len(order) < NMAX:
        best, bk = -1.0, None
        p0 = prec(n)
        for k in Q:
            if n[k] >= len(Q[k]):
                continue
            n2 = dict(n); n2[k] += 1
            g = (prec(n2) - p0) / D[k[0]]["cost"][Q[k][n[k]]]
            if g > best:
                best, bk = g, k
        if bk is None:
            break
        order.append((bk[0], bk[1], Q[bk][n[bk]])); n[bk] += 1
    return order, n


def write_list(D, order, path):
    hdr = ["rank", "source_id1", "source_id2", "ra1", "dec1", "ra2", "dec2", "G1", "G2", "bp_rp1", "bp_rp2", "d_pc", "s_AU",
           "theta_arcsec", "ruwe1", "ruwe2", "hemisphere", "sample", "bin", "cost_min"]
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(hdr)
        for r, (sm, b, i) in enumerate(order, 1):
            d = D[sm]
            w.writerow([r, d["sid1"][i], d["sid2"][i], f"{d['ra1'][i]:.3f}", f"{d['dec1'][i]:.3f}", f"{d['ra2'][i]:.3f}",
                        f"{d['dec2'][i]:.3f}", f"{d['phot_g_mean_mag1'][i]:.3f}", f"{d['phot_g_mean_mag2'][i]:.3f}",
                        f"{d['bp_rp1'][i]:.3f}", f"{d['bp_rp2'][i]:.3f}", f"{d['d'][i]:.1f}", f"{1000 * d['s'][i]:.0f}",
                        f"{d['th'][i]:.2f}", f"{d['ruwe1'][i]:.3f}", f"{d['ruwe2'][i]:.3f}", d["hemi"][i], sm, b,
                        f"{d['cost'][i]:.1f}"])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--mode", required=True, choices=("pool", "list"))
    a = ap.parse_args()
    D = {sm: load(sm) for sm in ("U", "V")}
    lines = []
    P = lambda s: (print(s, flush=True), lines.append(s))
    if a.mode == "pool":
        C = counts(D)
        P("DR4TGT1 pool counts (non-velocity columns only; planning product)")
        for sm, d in D.items():
            P(f"  sample {sm}: {len(d['s']):,d} pairs, sha256 {SHA[sm][:16]} (checked), RUWE edge {d['redge']:.4f}")
        P(f"{'pool':<12} {'sample':<6} {'close':>6} {'wide':>6} {'cl N/S':>10} {'wd N/S':>10}  12-bin counts 0.3..30 kAU")
        for name, r in C.items():
            for sm, x in r.items():
                P(f"{name:<12} {sm:<6} {x['close']:>6} {x['wide']:>6} {x['close_N']:>4}/{x['close_S']:<5} {x['wide_N']:>4}/{x['wide_S']:<5}  {x['bins12']}")
        np.savez(os.path.join(SCR, "tgt1_pools.npz"),
                 **{f"{sm}|{nm}": pool_mask(D[sm], **kw) for sm in D
                    for nm, kw in (("G12", dict(glim=12.0)), ("G13", dict(glim=13.0)), ("G14", dict(glim=14.0)),
                                   ("G13_ruwe1.2", dict(glim=13.0, ruwe="lt1.2")))})
        json.dump(dict(counts=C, redge={sm: D[sm]["redge"] for sm in D}, sample_sha=SHA,
                       inputs={sm: [rel(CAT[sm]) if sm == "U" else "DR4UX1 ux1_sample_V.csv (session scratch; hash-checked)",
                                    rel(STAGEA[sm]), rel(TABLES[sm])] for sm in D}),
                  open(os.path.join(HERE, "tgt1_pool.json"), "w"), indent=1)
        open(os.path.join(HERE, "tgt1_pool.out"), "w").write("\n".join(lines) + "\n")
        return
    lev = json.load(open(os.path.join(HERE, "tgt1_leverage.json")))
    order, n = rank(D, lev)
    out_csv = os.path.join(HERE, "DR4TGT1_targets.csv")
    write_list(D, order, out_csv)
    h_main = sha256(out_csv)
    P(f"list: {len(order)} pairs, sha256 {h_main[:16]}; per queue {dict((f'{k[0]}-{k[1]}', v) for k, v in n.items())}")
    hem = {}
    for sm, b, i in order:
        hem[(sm, b, D[sm]['hemi'][i])] = hem.get((sm, b, D[sm]['hemi'][i]), 0) + 1
    P("  by sample/bin/hemisphere: " + ", ".join(f"{k[0]}-{k[1]}-{k[2]} {v}" for k, v in sorted(hem.items())))
    tot = sum(D[sm]["cost"][i] for sm, b, i in order)
    P(f"  total cost of the list (cost model of section 3): {tot / 60:.0f} h; median per pair {np.median([D[sm]['cost'][i] for sm, b, i in order]):.0f} min")
    res = dict(n_list=len(order), sha256=h_main, per_queue={f"{k[0]}-{k[1]}": v for k, v in n.items()},
               by_hemi={"-".join(k): v for k, v in hem.items()}, total_cost_h=tot / 60)
    # ---- twins
    # TWk: the guard refuses a velocity column
    try:
        Guard({"v_perp_kms": 1}, "twk")["v_perp_kms"]; twk = False
    except KeyError:
        twk = True
    _orig = tuple(PAIR_COLS)
    try:
        read_pairs.__globals__["PAIR_COLS"] = _orig + ("v_perp_kms",); read_pairs(CAT["U"]); twk2 = False
    except KeyError:
        twk2 = True
    finally:
        read_pairs.__globals__["PAIR_COLS"] = _orig
    assert PAIR_COLS == _orig
    P(f"TWk key guard raises on v_perp_kms (direct / via CSV reader): {twk} / {twk2} -> {'PASS' if twk and twk2 else 'FAIL'}")
    # TWv: velocity columns deleted from the inputs
    Dv = {}
    for sm in ("U", "V"):
        src = CAT[sm]; dst = os.path.join(SCR, f"twv_{sm}.csv")
        with open(src, newline="") as f, open(dst, "w", newline="") as g:
            rd = csv.reader(f); w = csv.writer(g, lineterminator="\n")
            hdr = next(rd); keep = [i for i, h in enumerate(hdr) if h not in ("v_perp_kms", "n_rv")]
            w.writerow([hdr[i] for i in keep])
            for r in rd:
                w.writerow([r[i] for i in keep])
        sa = os.path.join(SCR, f"twv_stageA_{sm}.npz")
        if not os.path.exists(sa):
            z = np.load(STAGEA[sm]); np.savez(sa, **{k: z[k] for k in STAR_COLS})
        Dv[sm] = load(sm, cat=dst, stagea=sa, check_sha=False)
    order_v, _ = rank(Dv, lev)
    tv = os.path.join(SCR, "twv_targets.csv"); write_list(Dv, order_v, tv)
    twv = sha256(tv) == h_main
    P(f"TWv velocity columns deleted (CSV v_perp_kms, n_rv; stage_A reduced to {len(STAR_COLS)} columns): list sha256 {sha256(tv)[:16]} -> {'PASS' if twv else 'FAIL'}")
    # TWg: planted magnitudes
    sm1, b1, i1 = order[0]
    cands = []
    for sm, d in D.items():
        m_other = d["inr"] & (np.fmax(d["ruwe1"], d["ruwe2"]) <= d["redge"]) & (d["th"] > THETA) & d["q2"] & (d["Gf"] > G_LIM)
        for i in np.where(m_other)[0]:
            cands.append((d["Gf"][i], sm, i))
    _, sm2, i2 = min(cands)
    Dg = {sm: dict(D[sm]) for sm in D}
    for sm, i, gnew in ((sm1, i1, 13.5), (sm2, i2, 12.0)):
        d = Dg[sm]
        g1, g2 = d["phot_g_mean_mag1"].copy(), d["phot_g_mean_mag2"].copy()
        if g1[i] >= g2[i]:
            g1[i] = gnew
        else:
            g2[i] = gnew
        d["phot_g_mean_mag1"], d["phot_g_mean_mag2"] = g1, g2
        d["Gf"] = np.fmax(g1, g2)
        b1_ = g1 <= g2
        d["dec_b"] = np.where(b1_, d["dec1"], d["dec2"]); d["hemi"] = np.where(d["dec_b"] >= 0, "N", "S")
    order_g, _ = rank(Dg, lev)
    keyf = lambda o: [(sm, int(i)) for sm, b, i in o]
    kg, k0 = keyf(order_g), keyf(order)
    left = (sm1, int(i1)) not in kg
    entered = (sm2, int(i2)) in kg
    pos2 = kg.index((sm2, int(i2))) + 1 if entered else None
    hemi2 = Dg[sm2]["hemi"][i2]
    rest0 = [x for x in k0 if x != (sm1, int(i1)) and D[x[0]]["hemi"][x[1]] == hemi2]
    restg = [x for x in kg if x != (sm2, int(i2)) and D[x[0]]["hemi"][x[1]] == hemi2]
    common = set(rest0) & set(restg)
    same = [x for x in rest0 if x in common] == [x for x in restg if x in common] and len(common) >= len(rest0) - 1
    twg = left and entered and same
    P(f"TWg planted magnitudes: rank-1 pair ({sm1}, {D[sm1]['sid1'][i1]}) set to G 13.5 -> left the list: {left}; "
      f"pair ({sm2}, {D[sm2]['sid1'][i2]}, G_faint {D[sm2]['Gf'][i2]:.3f}) set to G 12.0 -> entered: {entered} at rank {pos2}; "
      f"other {hemi2} rows in the same relative order: {same} -> {'PASS' if twg else 'FAIL'}")
    # information only (D-TGT1-01): the greedy interleaves queues, so a change in one queue can move rows of other queues;
    # check instead that the SET of rows changes by exactly the two planted pairs and that the order inside every queue holds
    q0 = {}; qg = {}
    for o, q in ((order, q0), (order_g, qg)):
        for sm, b, i in o:
            q.setdefault((sm, b), []).append(int(i))
    set_ok = (set(k0) - set(kg) == {(sm1, int(i1))}) and (set(kg) - set(k0) == {(sm2, int(i2))})
    inq = all([x for x in q0.get(k, []) if x != int(i1) or k[0] != sm1] == [x for x in qg.get(k, []) if x != int(i2) or k[0] != sm2]
              for k in set(q0) | set(qg))
    P(f"TWg information (D-TGT1-01): row set changes by exactly the two planted pairs: {set_ok}; order inside every queue unchanged: {inq}")
    res["twins"] = dict(TWk=bool(twk and twk2), TWv=bool(twv), TWg=bool(twg), TWg_entered_rank=pos2,
                        TWg_info_set_ok=bool(set_ok), TWg_info_within_queue=bool(inq))
    json.dump(res, open(os.path.join(HERE, "tgt1_list.json"), "w"), indent=1)
    open(os.path.join(HERE, "tgt1_list.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
