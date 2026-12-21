#!/usr/bin/env python3
"""PFT2: PFT1's O3 and O4 re-registered with a polarisation tensor selector (FROZEN_CRITERIA.md).

PFT1's committed pft1_frame.py is executed by string slicing, not edited (definitions up to its G_cos block, its
backgrounds block, detpoly_gen/roots_of from its O3 block, its O4 constants and radiation machinery). The only
rebinding is ETAF, asserted to occur once. Each eta runs in its own process.

Selector S_pol: a mode (eigen null vector e of M(w, k) at a real positive k root) is a tensor iff
f_T = (|e5|^2 + |e6|^2) / sum |e_i|^2 > 1/2 (h_plus, h_cross). Clean separation: every f_T >= 1 - 1e-6 or <= 1e-6.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B pft2_selector.py [--mutate M1|M2|M3]
Addendum A1: multiplicity = cluster root count; no-null clusters fail; O3 at every root of a tensor cluster.
Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.
"""
import json, os, sys, time, multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PF = os.path.join(ROOT, "closure_2026_12_19", "PFT1_preferred_frame_tests", "pft1_frame.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
assert MUT in (None, "M1", "M2", "M3")
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"pft2_selector{TAG}.out")
JSONF = os.path.join(HERE, f"pft2_results{TAG}.json")

GRADED = ["0.999999999999", "0.999999", "0.999"]
CONTROL = "1.25"
INFO = "0.99"
PFT1_O3, PFT1_O4 = 2.582e-35, 7.547e-14
SEP = "1e-6"

def sl(src, a, b=None):
    i = src.index(a)
    return src[i:] if b is None else src[i:src.index(b, i)]

def load_pft1(eta):
    src = open(PF).read()
    H = "# =========================================================================== "
    part = src[:src.index(H + "G_cos")]
    rep = ('ETAF = mp.mpf("1.25")', f'ETAF = mp.mpf("{eta}")')
    assert part.count(rep[0]) == 1
    part = part.replace(*rep)
    code = part + sl(src, H + "backgrounds", H + "O1 + O2") + sl(src, H + "O3", "def tensor_dev") \
        + sl(src, H + "O4", "O4, o4w, o4_ok_n")
    g = {"__name__": "pft1lib", "__file__": PF}
    saved_argv, saved_out = sys.argv, sys.stdout
    sys.argv = [PF]                                     # PFT1 itself runs unmutated; PFT2 mutations act below
    sys.stdout = open(os.devnull, "w")
    try:
        exec(compile(code, PF, "exec"), g)
    finally:
        sys.stdout = saved_out; sys.argv = saved_argv
    return g

def run_eta(eta):
    T0 = time.time()
    g = load_pft1(eta)
    mp = g["mp"]
    alpha = mp.mpf("1e-2") if MUT == "M3" else mp.mpf(0)
    if MUT == "M2": g["XIT"] = 1 - mp.mpf("1e-12")
    XIT = g["XIT"]
    argv, Mk, detpoly_gen, roots_of = g["argv"], g["Mk"], g["detpoly_gen"], g["roots_of"]
    Jquad, QB, radiation = g["Jquad"], g["QB"], g["radiation"]
    sepd = mp.mpf(SEP)

    def modes(par, wv):
        """PFT1's radiation() body, per eigen null vector, with the tensor weight f_T recorded."""
        nf = 10
        a = argv(par, alpha, XIT) + [mp.mpf(wv)]
        Cs = [mp.matrix(Mk_(*a).tolist()) for Mk_ in Mk]
        rts = roots_of(detpoly_gen(Cs, mp.mpf(wv)), mp.mpf(wv))
        if rts is None: return None
        real_pos = [mp.re(r) for r in rts if mp.re(r) > 0 and abs(mp.im(r)) <= mp.mpf(10) ** -40 * abs(r)]
        cls = []
        for r in sorted(real_pos):
            if cls and abs(r - cls[-1][0]) <= mp.mpf(10) ** -30 * r: cls[-1].append(r)
            else: cls.append([r])
        out = []
        for cid, cl in enumerate(cls):
            km = cl[0]
            A = Cs[0] + km * Cs[1] + km * km * Cs[2]
            dA = Cs[1] + 2 * km * Cs[2]
            mag = [[abs(Cs[0][i, j]) + abs(km * Cs[1][i, j]) + abs(km * km * Cs[2][i, j]) for j in range(nf)] for i in range(nf)]
            sc = [1 / mp.sqrt(max(max(mag[i]), mp.mpf(10) ** -280)) for i in range(nf)]
            As = mp.matrix([[sc[i] * A[i, j] * sc[j] for j in range(nf)] for i in range(nf)])
            U_, Sv, V = mp.svd_c(As)
            Vh = V.transpose_conj()
            nulls = [i for i in range(nf) if Sv[i] < mp.mpf(10) ** -100 * Sv[0]]
            if not nulls:                                   # A1 item 2: not dropped silently
                out.append({"cid": cid, "nonull": True, "k_over_w": km / wv, "fT": mp.mpf(-1), "power": mp.mpf(0),
                            "mult": len(cl), "roots_kw": [x / wv for x in cl]})
                continue
            Nb = mp.matrix(nf, len(nulls))
            for c_, i in enumerate(nulls):
                for r_ in range(nf): Nb[r_, c_] = sc[r_] * Vh[r_, i]
            Ar = Nb.transpose_conj() * dA * Nb
            Ar = (Ar + Ar.transpose_conj()) / 2
            ev, EV = mp.eighe(Ar) if hasattr(mp, "eighe") else mp.eigh(Ar)
            for jj in range(len(nulls)):
                e = Nb * EV[:, jj]
                tot = sum(abs(e[i]) ** 2 for i in range(nf))
                fT = (abs(e[5]) ** 2 + abs(e[6]) ** 2) / tot
                pw = mp.mpf(0)
                for Qb in QB:
                    pw += abs((e.transpose_conj() * Jquad(Qb, wv, km))[0]) ** 2 / abs(ev[jj])
                out.append({"cid": cid, "k_over_w": km / wv, "fT": fT, "power": km * km * pw, "km": km,
                            "mult": len(cl), "roots_kw": [x / wv for x in cl]})
        return out

    def is_tensor(m):
        if MUT == "M1": return abs(m["k_over_w"] - 1) < mp.mpf("1e-3")
        return m["fT"] > mp.mpf(1) / 2

    def point_info(ms):
        # A1: a cluster's class is shared by all its modes; multiplicity = its root count; no-null clusters fail
        clean = all(m["fT"] >= 1 - sepd or m["fT"] <= sepd for m in ms) and not any(m.get("nonull") for m in ms)
        cids = sorted(set(m["cid"] for m in ms))
        cls_t = {}
        for cid in cids:
            flags = set(is_tensor(m) for m in ms if m["cid"] == cid and not m.get("nonull"))
            if len(flags) != 1: clean = False
            cls_t[cid] = (True in flags) if len(flags) == 1 else False
        ten = [m for m in ms if not m.get("nonull") and cls_t[m["cid"]]]
        oth = [m for m in ms if not m.get("nonull") and not cls_t[m["cid"]]]
        troots = [x for cid in cids if cls_t[cid] for x in next(m for m in ms if m["cid"] == cid)["roots_kw"]]
        oroots = [x for cid in cids if not cls_t[cid] for x in next(m for m in ms if m["cid"] == cid)["roots_kw"]]
        ten_ok = len(troots) == 2 and all(abs(x - 1) < mp.mpf("1e-15") for x in troots) \
            and not any(abs(x - 1) < mp.mpf("1e-15") for x in oroots)
        return clean, ten, oth, ten_ok, troots

    def mrep(ms):
        return [(mp.nstr(m["k_over_w"] - 1, 4), mp.nstr(m["fT"], 4), mp.nstr(m["power"], 4), m["mult"]) for m in ms]

    a0L, bg, bg_a, bg_b = g["a0L"], g["bg"], g["bg_a"], g["bg_b"]
    FOOTS, THS, AU, LSTAR_M, c_SI = g["FOOTS"], g["THS"], g["AU"], g["LSTAR_M"], g["c_SI"]
    BETA, ETAF, WL, R_WZ, MTOT = g["BETA"], g["ETAF"], g["WL"], g["R_WZ"], g["MTOT"]
    r = {"eta": eta, "O3": {}, "O4": {}, "consistency_max_rel": "0"}
    o3w, o3_fail_solve, c2_ok, clean_all = mp.mpf(0), False, True, True
    worst_cons = mp.mpf(0)
    k100 = 2 * mp.pi * 100 * LSTAR_M / c_SI
    for foot in FOOTS:
        for bname, mk in (("y=0 (cosmological)", lambda th: bg(a0L(foot), 0, BETA, ETAF, theta=th)),
                          ("a (record, 1 AU)", lambda th: bg_a(foot, mp.mpf(AU), th))):
            for th in THS:
                ms = modes(mk(th), k100)
                key = f"{foot} | {bname} | theta={mp.nstr(th, 4)}"
                if ms is None:
                    o3_fail_solve = True; r["O3"][key] = "root solve failed"; continue
                clean, ten, oth, ten_ok, troots = point_info(ms)
                clean_all &= clean; c2_ok &= ten_ok and clean
                # A1 item 3: c_T - 1 = w/r - 1 at every root of every tensor cluster
                devs = [1 / x - 1 for x in troots]
                for d in devs:
                    if abs(d) > abs(o3w): o3w = d
                if len(troots) == 0: o3_fail_solve = True
                r["O3"][key] = {"clean": clean, "n_tensor": len(troots), "tensor_ok": ten_ok,
                                "c_T_minus_1": [mp.nstr(d, 4) for d in devs], "modes(k/w-1, fT, power)": mrep(ms)}
    r["O3_worst"] = o3w
    o4w, o4_bad = mp.mpf(0), False
    for foot in FOOTS:
        for bname, bf in (("a (record: Galactic x_e, local g)", bg_a), ("b (local saturation)", bg_b), ("y=0 (info: unscreened)", None)):
            for th in THS + [3 * mp.pi / 4, mp.pi]:
                par = bf(foot, R_WZ, th, M_kg=MTOT) if bf else bg(a0L(foot), 0, BETA, ETAF, theta=th)
                ms = modes(par, WL)
                key = f"{foot} | {bname} | theta={mp.nstr(th, 4)}"
                if ms is None:
                    if bf: o4_bad = True
                    r["O4"][key] = "root solve failed"; continue
                # self-consistency: per-cluster sums equal PFT1's radiation() powers (alpha as run)
                rad = radiation(par, WL, alpha=alpha)
                for o in (rad or []):
                    s = sum(m["power"] for m in ms if abs(m["k_over_w"] - o["k_over_w"]) <= mp.mpf(10) ** -30)
                    if o["power"] > 0: worst_cons = max(worst_cons, abs(s / o["power"] - 1))
                clean, ten, oth, ten_ok, troots = point_info(ms)
                tp = sum(m["power"] for m in ten)
                op = sum(m["power"] for m in oth)
                frac = op / tp if tp > 0 else mp.inf
                if bf:
                    clean_all &= clean; c2_ok &= ten_ok and clean
                    o4w = max(o4w, frac)
                    if tp <= 0: o4_bad = True
                r["O4"][key] = {"clean": clean, "n_tensor": len(troots), "tensor_ok": ten_ok, "fraction": mp.nstr(frac, 4),
                                "modes(k/w-1, fT, power)": mrep(ms)}
    r["O4_worst"] = o4w
    r["consistency_max_rel"] = mp.nstr(worst_cons, 3)
    r["c2_ok"], r["clean_all"], r["solve_failed"] = c2_ok, clean_all, o3_fail_solve or o4_bad
    r["O3_ok"] = (not o3_fail_solve) and mp.mpf("-3e-15") <= o3w <= mp.mpf("7e-16")
    r["O4_ok"] = (not o4_bad) and o4w < mp.mpf("1.3e-4")
    r["O3_worst"], r["O4_worst"] = mp.nstr(o3w, 4), mp.nstr(o4w, 4)
    r["runtime_s"] = round(time.time() - T0, 1)
    return r

def main():
    T0 = time.time()
    lines, checks, res = [], [], {"mutate": MUT}
    def log(s):
        print(s, flush=True); lines.append(s)
    def check(cid, ok, val, thr):
        checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
        log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")
    log(f"PFT2  mutate={MUT}  selector={'speed window 1e-3 (M1)' if MUT == 'M1' else 'polarisation f_T > 1/2'}  "
        f"graded eta/gamma_L {GRADED}; control {CONTROL}; info {INFO}")
    etas = [CONTROL] + GRADED + [INFO]
    with mpr.get_context("fork").Pool(len(etas)) as pool:
        out = dict(zip(etas, pool.map(run_eta, etas)))
    res["per_eta"] = out
    for e in etas:
        o = out[e]
        log(f"  eta={e}: O3 worst c_T-1 {o['O3_worst']}  O4 max fraction {o['O4_worst']}  clean {o['clean_all']}  "
            f"tensor id {o['c2_ok']}  solve_failed {o['solve_failed']}  power consistency {o['consistency_max_rel']}  "
            f"({o['runtime_s']} s)")
        for kk, vv in o["O3"].items():
            log(f"    O3 {kk}: " + (vv if isinstance(vv, str) else f"c_T-1 {vv['c_T_minus_1']}; modes {vv['modes(k/w-1, fT, power)']}"))
        for kk, vv in o["O4"].items():
            log(f"    O4 {kk}: " + (vv if isinstance(vv, str) else f"fraction {vv['fraction']}; clean {vv['clean']}; n_tensor {vv['n_tensor']}"))
    c = out[CONTROL]
    e3 = abs(float(c["O3_worst"]) / PFT1_O3 - 1); e4 = abs(float(c["O4_worst"]) / PFT1_O4 - 1)
    check("C1", c["clean_all"] and not c["solve_failed"] and e3 < 1e-3 and e4 < 1e-3,
          f"O3 {c['O3_worst']} vs {PFT1_O3} (rel {e3:.2e}); O4 {c['O4_worst']} vs {PFT1_O4} (rel {e4:.2e}); clean {c['clean_all']}",
          "PFT1's values at its candidate to relative 1e-3; clean separation")
    check("C2", all(out[e]["c2_ok"] and not out[e]["solve_failed"] for e in GRADED),
          "; ".join(f"{e}: {out[e]['c2_ok']}" for e in GRADED),
          "clean separation, two tensors within 1e-15 of c, no non-tensor within 1e-15, every graded point")
    check("O3", all(out[e]["O3_ok"] for e in GRADED), "; ".join(f"{e}: {out[e]['O3_worst']}" for e in GRADED),
          "-3e-15 <= c_T - 1 <= 7e-16 (GW170817), 100 Hz, y = 0 and (a), both footings, theta grid")
    check("O4", all(out[e]["O4_ok"] for e in GRADED), "; ".join(f"{e}: {out[e]['O4_worst']}" for e in GRADED),
          "non-tensor/tensor power < 1.3e-4 (double pulsar), (a) and (b), both footings, 5 angles")
    ctl = checks[0]["pass"] and checks[1]["pass"]
    if not ctl:
        word = "NOT EVALUABLE"
    elif checks[2]["pass"] and checks[3]["pass"]:
        word = "PFT2-SELECTOR-CLEARS"
    else:
        failed = [f"{e} ({'O3' if not out[e]['O3_ok'] else ''}{' O4' if not out[e]['O4_ok'] else ''})"
                  for e in GRADED if not (out[e]["O3_ok"] and out[e]["O4_ok"])]
        word = "PFT2-STILL-EXCLUDED: " + ", ".join(failed)
    npass = sum(ch["pass"] for ch in checks)
    log(f"  info eta={INFO}: O3 {out[INFO]['O3_worst']} ok {out[INFO]['O3_ok']}; O4 {out[INFO]['O4_worst']} ok {out[INFO]['O4_ok']}; "
        f"tensor id {out[INFO]['c2_ok']}")
    log(f"PFT2 checks {npass}/{len(checks)}   WORD: {word}")
    res["checks"], res["word"], res["n_pass"] = checks, word, npass
    REG = {"M1": "O3", "M2": "O3", "M3": "O4"}
    if MUT:
        bite = next(ch for ch in checks if ch["id"] == REG[MUT])
        log(f"mutation {MUT}: registered bite {REG[MUT]} {'FAILS as registered' if not bite['pass'] else 'DOES NOT FAIL (mutation did not bite)'}")
        res["bite"] = {"check": REG[MUT], "fails": not bite["pass"]}
    res["runtime_s"] = round(time.time() - T0, 1)
    open(OUTF, "w").write("\n".join(lines) + "\n")
    json.dump(res, open(JSONF, "w"), indent=1, default=str)
    if MUT:
        sys.exit(1 if res["bite"]["fails"] else 0)
    sys.exit(0 if npass == len(checks) else 1)

if __name__ == "__main__":
    main()
