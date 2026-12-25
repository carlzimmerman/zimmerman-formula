#!/usr/bin/env python3
"""STA1, claim S4 and its known answers (FROZEN_CRITERIA.md 70d4f8c8d9): the clock's ripple in a whole galaxy, round shells and spherical harmonics.
  python3 -B sta1_galaxy.py canonical | alt   -> sta1_galaxy_<footing>.out
tau = T(r) Y_l, charge held or not (section 3: it enters through e alone). Candidate:
  motion = least over eta of Int e K e,  e = grad eta + s T' (dot);   store = Int P s |grad_across tau|^2 + lam/(8 pi G) Int (lap tau)^2
Record (RFM3): motion = - greatest over u of the response of u to P.grad tau';  store = lam/(8 pi G)(lap tau)^2 - P s (d_r tau)^2 + rho_calm y |grad tau|^2.
Halos, meshes and elements: cct1_halo.py (imported). c = G = 1, lengths in kpc. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "2"); HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "CCT1_can_one_term_steady_the_action"))
import numpy as np, cct1_halo as C; from scipy.linalg import eigh, cho_factor, cho_solve; PI = np.pi; LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
def forms(ed, non, at, l, lam, c, window=False):
    """motion and store on the mesh ed; the push lives in the first `non` elements. c = 1 candidate, 0 record. T: Hermite cubics; eta or u: continuous quadratics"""
    hh, r, w = C.quad(ed); b = at(r); ne = len(hh); N, Nu = 2 * ne + 2, 2 * non + 1; L2 = l * (l + 1); S, dS = C.lagr(C.X); H0, H1, H2 = C.herm(C.X); T, V, A, B = np.zeros((N, N)), np.zeros((N, N)), np.zeros((Nu, Nu)), np.zeros((Nu, N)); own = np.zeros((N, N))
    for e in range(ne):
        ix = 2 * e + np.arange(4); I = np.ix_(ix, ix); sc = np.array([1, hh[e], 1, hh[e]])[:, None]; f, d, dd = H0 * sc, H1 * sc / hh[e], H2 * sc / hh[e] ** 2; R = r[e]; q = lambda g, a, c_: (a * (w[e] * g)) @ c_.T; P, s = b["P"][e], b["s"][e]; R2 = 1. if window else R ** 2; lp = dd - window * f if window else dd + 2 * d / R - L2 * f / R ** 2
        V[I] += lam * q(R2 * (0 * R + 1), lp, lp) / (8 * PI)
        V[I] += window * q(P * s, f, f) if window else (L2 * q(P * s, f, f) if c else -q(R ** 2 * P * s, d, d) + q(b["rho"][e] * b["y"][e] * R ** 2, d, d) + L2 * q(b["rho"][e] * b["y"][e], f, f))
        if e < non:
            iu = 2 * e + np.arange(3); du = dS / hh[e]; A[np.ix_(iu, iu)] += q(R2 * b["Kl"][e], du, du) + (window if window else L2) * q(b["Kt"][e], S, S)
            if c: own[I] += q(R2 * b["Kl"][e] * s * s, f, f); B[np.ix_(iu, ix)] += q(R2 * b["Kl"][e] * s, du, f)
            else: B[np.ix_(iu, ix)] += q(R2 * P, S, d)
    if window: ku, k = np.arange(Nu), [i for i in range(N) if i not in (0, N - 2)]          # held at both ends, eta free: sines and cosines fit exactly
    else:
        ku = np.arange(0 if l == 0 else 1, Nu - 1); k = [i for i in range(N) if i not in ((0, 1) if l > 1 else (0,) if l == 1 else (1, N - 2))]; V += lam * outside(ed[-1], l, N)            # eta = 0 at the push's end; l = 0: an even tau is no ripple
    A, B = A[np.ix_(ku, ku)], B[ku]; T = own - B.T @ cho_solve(cho_factor(A), B); T, V, own = T[np.ix_(k, k)], V[np.ix_(k, k)], own[np.ix_(k, k)]; d = 1 / np.sqrt(np.diag(V)); return [(M + M.T) / 2 * d[:, None] * d for M in (T, V, own)]
def outside(R, l, N):
    """beyond the push's end, no wall: the cheapest continuation is a r^(-l-1) + b r^(1-l); its share of Int (lap tau)^2/8 pi is (R T' + (l+1) T)^2 (2l-1)/R / 8 pi, and nothing for l = 0"""
    M = np.zeros((N, N)); v = np.zeros(N); v[N - 2], v[N - 1] = l + 1, R; return M + (np.outer(v, v) * (2 * l - 1) / R / (8 * PI) if l else 0)
def mesh(h, n):
    """nodes at the kinks (calm edge, end of the law, end of the push); each zone gets elements by its width, two at least"""
    ed = [2e-3 * h.re]
    for a, b in ((2e-3 * h.re, h.re), (h.re, h.r1), (h.r1, h.rt)):
        if b > a * (1 + 1e-9): ed += list(np.geomspace(a, b, 2 + int(n * np.log(b / a) / 3) + 1)[1:-1]) + [b]
    return np.array(ed), len(ed) - 1
def ripples(h, l, lam, c, n=120): ed, non = mesh(h, n); T, V, own = forms(ed, non, h.at, l, lam, c); return eigh(T, V, eigvals_only=True), np.linalg.eigvalsh(V)[0], np.linalg.eigvalsh(own)[-1] if c else 1, eigh(own, V, eigvals_only=True)[-1] if c else 1
def main(ft):
    say("STA1, S4: the clock's ripple in a whole galaxy, %s" % ft); LAM = 1e-3
    p, s_, kl, kt, lam, k2, L = .3, .9, .25, .3 / .9, .02, 7., 1.3; at = lambda r: dict(P=0 * r + p, s=0 * r + s_, Kl=0 * r + kl, Kt=0 * r + kt, rho=0 * r, y=0 * r); T, V, _ = forms(np.linspace(0, L, 161), 160, at, 1, lam, 1, window=k2); e = np.sort(1 / eigh(T, V, eigvals_only=True)[::-1][:4]); hand = np.sort([((np.pi * j / L) ** 2 + p / s_ / kl * k2) * (1 + lam * ((np.pi * j / L) ** 2 + k2) ** 2 / (8 * PI * p * s_ * k2)) for j in range(1, 5)]); ok("KNOWN ANSWER, even push between walls", np.max(np.abs(e / hand - 1)) < 1e-4, "four slowest ripples against formula 3: " + ", ".join("%.1e" % x for x in e / hand - 1))
    h = C.Halo(1e11, ft, rh=6.); want = {"canonical": (.743, 1.83, 4.91), "alt": (.746, 1.83, 4.92)}[ft]; got = []
    for l in (0, 1, 2): v = ripples(h, l, LAM, 0)[0]; got.append(C.YR * C.C_ / C.KPC / np.sqrt(-v[0]))
    ok("KNOWN ANSWER, the action on record", all(abs(a / b - 1) < .01 for a, b in zip(got, want)), "slowest growth for l = 0, 1, 2: %s per year; two earlier programs, with a wall far outside, %s; e-fold of the round one %.2f years" % (", ".join("%.3f" % x for x in got), want, 1 / got[0]))
    say("\n  The candidate, lam = 0.001. motion: least and largest 1/omega^2 in the push's own unit; store: least eigenvalue of its scaled form (positive if positive everywhere); slowest period"); low, bot, top0 = 0, 1, 0
    for z in (0, 2, 5, 10):
        for Mb in (1e10, 1e11, 3e11, 1e12):
            q = C.Halo(Mb, ft, z); row = []
            for l in range(4):
                v, st, om, own = ripples(q, l, LAM, 1); low = min(low, v[0] / own); bot = min(bot, st)
                if l == 0: top0 = max(top0, v[-1] / own); row.append("l=0 motion %.0e of its parts" % (v[-1] / own))
                else: row.append("l=%d least %.0e, slowest %.3g yr" % (l, v[0] / own, 2 * PI * np.sqrt(v[-1]) * C.TK))
            say("    z = %-2d %-5.0e Msun, push ends at %-6.1f kpc: %s" % (z, Mb, q.rt, "; ".join(row)))
    ok("S4 motion nowhere negative", low > -1e-10, "least over all: %.1e of the largest part" % low); ok("S4 store nowhere negative", bot > -1e-12, "least eigenvalue of the scaled form %.1e (its largest is about 3; every part of it is a square)" % bot); ok("S4 no motion at l = 0", top0 < 1e-6, "largest motion of a round ripple %.1e of its parts" % top0)
    r = {n: [2 * PI * np.sqrt(ripples(h, l, LAM, 1, n)[0][-1]) * C.TK for l in (1, 2, 3)] for n in (60, 120, 240)}; g = [ripples(h, 0, LAM, 1, n) for n in (60, 120, 240)]; ok("S4 grid", max(abs(a / b - 1) for a, b in zip(r[120], r[240])) < .01, "slowest period for 1e11 Msun today, l = 1, 2, 3: %s years; other grids %s, %s; round ripple's motion on three grids %s" % (", ".join("%.4g" % x for x in r[240]), [round(x, 5) for x in r[60]], [round(x, 5) for x in r[120]], ", ".join("%.0e" % (x[0][-1] / x[3]) for x in g)))
    hi = [2 * PI * np.sqrt(ripples(h, l, LAM, 1, 160)[0][-1]) * C.TK for l in (5, 10, 20, 40)]; say("  l = 5, 10, 20, 40: slowest period %s years" % ", ".join("%.3g" % x for x in hi))
    for lam in (1e-9, 0.):
        t = []
        for l in (1, 2, 3):
            try: v, st, om, own = ripples(h, l, lam if lam else 1e-16, 1); t.append("l=%d least motion %.0e, store %.0e, slowest %.3g yr" % (l, v[0] / own, st, 2 * PI * np.sqrt(v[-1]) * C.TK))
            except np.linalg.LinAlgError: t.append("l=%d store not positive on this grid" % l)
        say("  no vote, lam = %g%s: %s" % (lam, "" if lam else " (1e-16 on the grid)", "; ".join(t)))
    raw = store(h, 2, -LAM); ok("SABOTAGE lam = -0.001", raw < 0, "the store form of l = 2 has the eigenvalue %.1e: ripples of negative energy" % raw)
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: STA1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "sta1_galaxy_%s.out" % ft), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
def store(h, l, lam):
    """least eigenvalue of the store form in units of its own size"""
    ed, _ = mesh(h, 120); hh, r, w = C.quad(ed); b = h.at(r); N = 2 * len(hh) + 2; V = np.zeros((N, N)); W = np.zeros((N, N)); H0, H1, H2 = C.herm(C.X); L2 = l * (l + 1)
    for e in range(len(hh)): ix = 2 * e + np.arange(4); I = np.ix_(ix, ix); sc = np.array([1, hh[e], 1, hh[e]])[:, None]; f, d, dd = H0 * sc, H1 * sc / hh[e], H2 * sc / hh[e] ** 2; R = r[e]; lp = dd + 2 * d / R - L2 * f / R ** 2; q = lambda g, a, c: (a * (w[e] * g)) @ c.T; V[I] += lam * q(R ** 2, lp, lp) / (8 * PI) + L2 * q(b["P"][e] * b["s"][e], f, f); W[I] += abs(lam) * q(R ** 2, lp, lp) / (8 * PI)
    V += lam * outside(ed[-1], l, N); W += abs(lam) * outside(ed[-1], l, N); k = np.arange(2, N); d = 1 / np.sqrt(np.diag(W)[k]); return eigh(V[np.ix_(k, k)] * d[:, None] * d, W[np.ix_(k, k)] * d[:, None] * d, eigvals_only=True, subset_by_index=[0, 0])[0]
if __name__ == "__main__": sys.exit(main(sys.argv[1]))
