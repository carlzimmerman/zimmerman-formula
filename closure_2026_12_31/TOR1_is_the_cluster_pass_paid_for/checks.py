#!/usr/bin/env python3
"""TOR1, known answers KB1 and KB2 of the program of part B.   python3 -B checks.py
KB1. tor1.py with "orig" against lbl1.py with "orig", 0.1 billion years taken up from LBL1's snapshot at 2 billion years (letting go goes on there), the same dice: places, speeds, states bit for bit.
KB2. One round of touches by the rule "paid" on made-up numbers: 20,000 bits, all calm, not held, all to be let go, height at the place drawn from -400,000 to +50,000. Own touches: momentum, and motion lost = price.
     Cluster: the bit's half. Who can pay goes, who cannot stays calm."""
import ctypes, importlib.util, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LBL = os.path.join(HERE, "..", "LBL1_the_label_from_fields", "lbl1.py"); RUN = os.path.join(HERE, "..", "..", "_external_data", "lbl1", "runs"); sys.path.insert(0, HERE)
import tor1 as T
sp = importlib.util.spec_from_file_location("lbl1", LBL); L1 = importlib.util.module_from_spec(sp); sp.loader.exec_module(L1); L1.SO = T.SO   # its compiled copy goes into this lane's folder
GR = dict(lm=6, ns=256, nth=16)
def take(M, rule, gal, orb, t, S="P"):
    z = np.load(f"{RUN}/P_{gal}_{orb}_d1_orig_t{t}.npz"); s = M.Sim(S, gal, orb, 10000, 1, grid=GR, rule=rule)
    s.cen[:], s.vc[:] = z["cen"], z["vc"]; s.x[:] = z["x"]+z["cen"]; s.v[:] = z["v"]+z["vc"]; s.st[:] = z["st"]; s.force(); return s
if __name__ == "__main__":
    a, b = take(T, "orig", "3e10", "round500", 2), take(L1, "orig", "3e10", "round500", 2); n0 = (a.st == 3).sum(); a.go(25); b.go(25); same = [bool(np.array_equal(getattr(a, k), getattr(b, k))) for k in ("x", "v", "st")]
    print(f"{'PASS' if all(same) else 'FAIL'} KB1. places, speeds, states the same bit for bit after 0.1 billion years: {same}; broken {n0} to {(a.st == 3).sum()}, let go for nothing {a.book[0]:.0f}, height there (l = 6) {a.book[1]/max(a.book[0],1):.0f}, rise of F by the program's own sum {a.book[4]/max(a.book[0],1):.0f} for a unit of their mass")
    s = take(T, "paid", "3e10", "round500", 2); n = 20000; rng = np.random.default_rng(5); v = rng.normal(0, 500, (n, 3)); v0 = v.copy(); st = np.ones(n, np.int8); held = np.zeros(n, np.int8); H = rng.uniform(-4e5, 5e4, n); lg = np.ones(n, np.int8); tch = np.zeros(n, np.int8); fr = np.zeros(n, np.int8)
    nb = np.array([rng.permutation(n)[:16] for _ in range(n)], np.int32); nb[nb == np.arange(n)[:, None]] = 0; z = np.zeros(n); R = np.full(n, 500.); cnt = np.zeros(4, np.int64); big = np.full(n, 1e9); P = T.P_
    def ctx(own): return T.Ctx(*[P(q) for q in (v, H, z, np.full(n, 1e9), z, np.zeros(n), np.zeros(n), np.zeros((n, 3)), np.zeros((n, 3)), R, st, held, fr, held, held, lg)], 1, 0, 1., 1., 1, 1.)
    keep = [np.full(n, 1e9), np.zeros(n), np.zeros(n), np.zeros((n, 3)), np.zeros((n, 3))]
    C = T.Ctx(*[P(q) for q in (v, H, z, keep[0], z, keep[1], keep[2], keep[3], keep[4], R, st, held, fr, held, held, lg)], 1, 0, 1., 1., 1, 1.)
    T.setup(s.L, "P", False); s.L.meet(n, ctypes.byref(C), P(nb), P(np.full(n, 1e9)), T.cd(1e-3), P(cnt), P(tch))   # cluster switched off: own touches only
    go = tch == 2; dv = v-v0; lost = .5*(v0**2).sum()-.5*(v**2).sum(); price = np.maximum(-H[go], 0).sum()
    w2 = None; stay = (tch == 1); print(f"     own touches: {cnt[0]} pairs, {go.sum()} bits let go, sum of momentum moved {np.abs((v-v0).sum(0)).max():.2e} (km/s, all bits)")
    T.setup(s.L, "P", True); v[:] = v0; st[:] = 1; tch[:] = 0; cnt[:] = 0; C2 = T.Ctx(*[P(q) for q in (v, H, z, keep[0], z, keep[1], keep[2], keep[3], keep[4], R, st, held, fr, held, held, lg)], 1, 0, 1., 1., 1, 1.)
    s.L.meet(n, ctypes.byref(C2), None, None, T.cd(.02), P(cnt), P(tch)); rate = 1-np.exp(-T.KM*np.interp(np.log(500.), s.L.lR, s.L.tb[7])*.02)
    print(f"     cluster: {cnt[2]} touches of {n} bits, by the rate {rate*n:.0f}; let go {(tch == 3).sum()}, share of those touched {(tch == 3).sum()/max(cnt[2],1):.3f}; not touched and yet changed {((tch == 0) & ((st != 1) | (np.abs(v-v0).sum(1) > 0))).sum()}")
    # pair by pair: own touches again, two bits at a time, with a known partner
    bad = mom = n_go = n_no = 0; worst = 0.
    for q in range(4000):
        v2 = rng.normal(0, rng.choice([60., 300., 900.]), (2, 3)); u = v2.copy(); st2 = np.ones(2, np.int8); H2 = rng.uniform(-4e5, 5e4, 2).copy(); lg2 = np.array([1, rng.integers(0, 2)], np.int8); t2 = np.zeros(2, np.int8); o = [np.zeros(2) for _ in range(8)]; o[0][:] = 1e9; h0 = np.zeros(2, np.int8); f2 = np.zeros(2, np.int8); z3 = np.zeros((2, 3)); nb2 = np.array([[1]*16, [0]*16], np.int32); c4 = np.zeros(4, np.int64); R2 = np.full(2, 500.); big2 = np.full(2, 1e9)
        C3 = T.Ctx(*[P(k) for k in (v2, H2, o[1], big2, o[2], o[3], o[4], z3, z3, R2, st2, h0, f2, h0, h0, lg2)], 1, 0, 1., 1., 1, 1.); T.setup(s.L, "P", False) if q == 0 else None
        s.L.meet(2, ctypes.byref(C3), P(nb2), P(np.full(2, 1e9)), T.cd(1e-2), P(c4), P(t2)); w = np.linalg.norm(u[0]-u[1]); w1 = np.linalg.norm(v2[0]-v2[1]); mom = max(mom, np.abs(v2.sum(0)-u.sum(0)).max())
        co = [4*max(-H2[i], 0) if lg2[i] else None for i in (0, 1)]; gone = t2 == 2; paid = sum(co[i] for i in (0, 1) if gone[i]); can = [lg2[i] and w*w >= co[i] for i in (0, 1)]
        if gone.any(): n_go += 1; worst = max(worst, abs(w1*w1-(w*w-paid))/(w*w)) if (st2 == 3).sum() == gone.sum() else worst
        elif any(can) and (st2 == 1).all(): bad += 1
        else: n_no += 1
    print(f"{'PASS' if mom < 1e-9 and worst < 1e-12 and bad == 0 and n_go > 300 and n_no > 300 else 'FAIL'} KB2. pairs: {n_go} with letting go, {n_no} without; momentum off by at most {mom:.1e}; w'^2 = w^2 - 4 cost off by at most {worst:.1e} of w^2; could pay and did not go: {bad}")
