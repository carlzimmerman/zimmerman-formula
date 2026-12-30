#!/usr/bin/env python3
"""Probe: decompose L.RESP into lens / neighbour / host blocks, exactly.
Checks that the three rebuilt matrices sum to L.RESP, then reports how much of the
p7 signal (and chi-square) each block carries for the two audit-flagged saved sets.
Read-only; writes nothing. Not a graded deliverable.
"""
import sys, json, os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
EP = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "closure_2026_12_28", "EVP1_every_part_at_once"))
sys.path.insert(0, EP)
import numpy as np
import evp1_lib as E
L = E.L
Z = np.load(os.path.join(L.HERE, "cache", "response.npz"))
RG = L.RG; IX = L.IX; lgl = Z["lgl"]; lgn = Z["lgn"]; WL = Z["WL"]; HM = Z["HM"]
L15 = Z["L15"]; NBA = Z["NBA"]; PTA = Z["PTA"]; HOST = Z["HOST"]
LGA = L.LGA
ia = lambda v: int(np.argmin(abs(LGA - round(float(v), 4))))
n = len(LGA)

def build(f):
    q = 0 if f == "canonical" else 1
    Rl = np.zeros((n, 60, 3000)); Rn = np.zeros((n, 60, 3000)); Rh = np.zeros((n, 60, 3000))
    for k, l in enumerate(lgl):
        a = ia(l)
        for b in range(4):
            Rl[a, 15 * b:15 * b + 15] += WL[k][b] * L15
    for k, l in enumerate(lgn):
        a = ia(l)
        Rn[a] += NBA[q, k].reshape(60, -1)
    for b in range(4):
        a = ia(HM[b]); Rh[a, 15 * b:15 * b + 15] += HOST[b]
    return Rl, Rn, Rh

for f in ("canonical", "alt"):
    Rl, Rn, Rh = build(f)
    print(f, "decomposition exact:", np.abs(Rl + Rn + Rh - L.RESP[f]).max())
    print(f, "  R_lens sum over bins = L15 tiled:", np.abs(Rl.sum(0) - np.tile(L15, (4, 1))).max())
    print(f, "  neighbour share of |RESP|: %.3f" % (np.abs(Rn).sum() / np.abs(L.RESP[f]).sum()))
    for tag, ss in (("search_canonical", None),):
        pass

saved = {}
for f in ("canonical", "alt"):
    s1 = json.load(open(os.path.join(EP, f"evp1_search_{f}.json")))
    s2 = json.load(open(os.path.join(EP, f"evp1_second_look_{f}.json")))
    saved[f] = [("search", s1["with row 1b, without part 7"]["set"]),
                ("second_look", s2["the same without row 1c (the page with addendum A1)"]["set"])]

def p7_of(f, P, use_lens=True, use_nb=True, use_host=True, use_pta=True):
    Rl, Rn, Rh = build(f)
    x = E.extra(L.LMB[:, None], RG[None] * 1e3, P, f, .3)
    d = np.diff(x, prepend=0., axis=1)
    m = PTA[0 if f == "canonical" else 1].reshape(60).copy() if use_pta else np.zeros(60)
    if use_lens: m = m + np.einsum("bik,bk->i", Rl, d)
    if use_nb:   m = m + np.einsum("bik,bk->i", Rn, d)
    if use_host: m = m + np.einsum("bik,bk->i", Rh, d)
    # baryons of the lens enter through RESP0[False] - PTA
    base = L.RESP[f + "0"][False] - PTA[0 if f == "canonical" else 1].reshape(60)
    m = m + base
    return m

print("\nfull-model check (rebuild vs E.light):")
for f in ("canonical", "alt"):
    for tag, P in saved[f]:
        m1 = E.light(P, f); m2 = p7_of(f, P)
        print(f, tag, "max|diff| %.3e" % np.abs(m1 - m2).max(), "p7 full %.4f vs %.4f" % (L.krr(m1), L.krr(m2)))

print("\np7 by component (chi-square, line 73.68):")
for f in ("canonical", "alt"):
    for tag, P in saved[f]:
        full = L.krr(p7_of(f, P))
        no_nb = L.krr(p7_of(f, P, use_nb=False))
        no_env = L.krr(p7_of(f, P, use_nb=False, use_pta=False))
        only_nb = L.krr(p7_of(f, P, use_lens=False, use_host=False, use_pta=False) - L.RESP[f + "0"][False] + PTA[0 if f == "canonical" else 1].reshape(60))
        # nb-only signal profile stats
        Rl, Rn, Rh = build(f)
        x = E.extra(L.LMB[:, None], RG[None] * 1e3, P, f, .3); d = np.diff(x, prepend=0., axis=1)
        m_nb = np.einsum("bik,bk->i", Rn, d)
        m_lens = np.einsum("bik,bk->i", Rl, d)
        print(f"  {f} {tag}: full {full:.3f} | without neighbour-halo term {no_nb:.3f} | without all env (nb+PTA) {no_env:.3f} | neighbour-term alone {only_nb:.1f}")
        print(f"      nb signal at outer ring of each group: {np.round(m_nb[[14,29,44,59]],3)}  lens: {np.round(m_lens[[14,29,44,59]],3)}  DK: {np.round(L.DK[[14,29,44,59]],3)}")
        print(f"      PTA: {np.round(PTA[0 if f == 'canonical' else 1].reshape(60)[[14,29,44,59]],3)}")
