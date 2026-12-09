#!/usr/bin/env python3
"""TSK1 -- the a0 technique (exhaustive dimension-pruned constant search + look-elsewhere null +
forced-kernel post-mortem) on the two tidal scales of HALI2's 5/5 band-pass screen.

Usage:  python3 tsk1_kernel.py controls   # planted + scrambled controls (run first)
        python3 tsk1_kernel.py real       # the one real read on T0, T2, T0/T2, per footing

Everything is frozen in FROZEN_CRITERIA.md (committed before this script was run on the real
targets).  No network.  Footings never pooled.
"""
import itertools, json, math, os, sys
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------- constants (SI) ----------------
G = 6.674e-11; C = 2.998e8; MPC = 3.0857e22
H0 = 67.4e3 / MPC; OMEGA_L = 0.685
RHO_C = 3 * H0 ** 2 / (8 * math.pi * G)
RHO_DE = OMEGA_L * RHO_C
LAMBDA = 8 * math.pi * G * RHO_DE / C ** 2
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
HBAR = 1.054571817e-34; MP = 1.67262192e-27; ME = 9.1093837e-31
# dims (L, M, T)
DIM = dict(G=(3, -1, -2), c=(1, 0, -1), H0=(0, 0, -1), rho_DE=(-3, 1, 0), rho_c=(-3, 1, 0),
           Lambda=(-2, 0, 0), a0=(1, 0, -2), hbar=(2, 1, -1), m_p=(0, 1, 0), m_e=(0, 1, 0))
CORE = ['G', 'c', 'H0', 'rho_DE', 'rho_c', 'Lambda', 'a0']
EXT = CORE + ['hbar', 'm_p', 'm_e']
DECO = [('2', 2.0), ('3', 3.0), ('pi', math.pi), ('Z', math.sqrt(32 * math.pi / 3))]
DIM_L1_MAX = 4          # sum |exponent| over dimensionful leaves, exponents in steps of 1/2
DECO_L1_MAX = 4         # sum |exponent| over {2, 3, pi, Z}, integer exponents
FORCED_DECO = {         # registry for Gate B: pure numbers forced by GR/Friedmann (atomos registry)
    'Z': 'a0 kernel sqrt(32pi/3) (Einstein 8pi x Friedmann 3)',
    'pi': 'measure pi (Einstein 8pi / sphere 4pi)',
    '3': 'Friedmann 3', '2': 'small integer (counts as the one free O(1) unless paired with pi)'}


def leaf_values(footing):
    return dict(G=G, c=C, H0=H0, rho_DE=RHO_DE, rho_c=RHO_C, Lambda=LAMBDA, a0=A0[footing],
                hbar=HBAR, m_p=MP, m_e=ME)


def exponent_vectors(n, l1max_halves):
    """All integer vectors (in units of 1/2) of length n with L1 <= l1max_halves."""
    out = []

    def rec(i, rem, cur):
        if i == n:
            out.append(tuple(cur)); return
        for e in range(-rem, rem + 1):
            cur.append(e); rec(i + 1, rem - abs(e), cur); cur.pop()
    rec(0, l1max_halves, [])
    return np.array(out, dtype=np.int16)


def deco_table():
    ex = exponent_vectors(len(DECO), DECO_L1_MAX)       # integer exponents here (not halves)
    logv = ex @ np.log10([v for _, v in DECO])
    return ex, logv, np.abs(ex).sum(1)


def library(names, footing, target_dim, exclude=()):
    """Every dimension-matched value: skeleton (dimensionful monomial) x decoration.
    Returns arrays log10 value, complexity, skeleton index, deco index, plus the tables."""
    names = [n for n in names if n not in exclude]
    lv = leaf_values(footing)
    ex = exponent_vectors(len(names), 2 * DIM_L1_MAX)       # halves
    dims = np.array([DIM[n] for n in names], float)          # (n,3)
    d = (ex / 2.0) @ dims
    keep = np.all(np.abs(d - np.array(target_dim, float)) < 1e-9, axis=1)
    sk = ex[keep]
    sk_log = (sk / 2.0) @ np.log10([lv[n] for n in names])
    sk_c = np.abs(sk).sum(1) / 2.0
    dex, dlog, dc = deco_table()
    logv = (sk_log[:, None] + dlog[None, :]).ravel()
    comp = (sk_c[:, None] + dc[None, :]).ravel()
    isk = np.repeat(np.arange(len(sk)), len(dlog))
    ideco = np.tile(np.arange(len(dlog)), len(sk))
    return dict(names=names, sk=sk, dex=dex, logv=logv, comp=comp, isk=isk, ideco=ideco)


def fmt(lib, i):
    sk = lib['sk'][lib['isk'][i]]; de = lib['dex'][lib['ideco'][i]]
    parts = []
    for n, e in zip(lib['names'], sk):
        if e:
            q = Fr(int(e), 2)
            parts.append(n if q == 1 else f"{n}^{q}")
    for (n, _), e in zip(DECO, de):
        if e:
            parts.append(n if e == 1 else f"{n}^{int(e)}")
    return ' * '.join(parts) if parts else '1'


def hits_in(lib, lo, hi, cmax=99):
    m = (lib['logv'] >= lo) & (lib['logv'] <= hi) & (lib['comp'] <= cmax)
    idx = np.where(m)[0]
    idx = idx[np.lexsort((np.abs(lib['logv'][idx] - 0.5 * (lo + hi)), lib['comp'][idx]))]
    return idx


def comp_levels(lib):
    return sorted(set(np.round(lib['comp'] * 2).astype(int) / 2.0))


def null_fraction(lib, width, centre_range, n_targets, seed):
    """Fraction of random intervals [c - width/2, c + width/2] (c uniform in log10 over centre_range)
    containing >= 1 library value of complexity <= C, for each complexity level C."""
    rng = np.random.default_rng(seed)
    cs = rng.uniform(centre_range[0], centre_range[1], n_targets)
    out = {}
    for cl in comp_levels(lib):
        v = np.sort(lib['logv'][lib['comp'] <= cl + 1e-9])
        a = np.searchsorted(v, cs - width / 2, 'left'); b = np.searchsorted(v, cs + width / 2, 'right')
        out[cl] = float(np.mean(b > a))
    return out, cs


def bits_for(p_null, mult, cap):
    if p_null <= 0:
        p_null = 1.0 / 600.0          # resolution floor of the 600-target null
    return min(-math.log2(p_null * mult), cap)


def read_target(lib, name, lo, hi, centre_range, mult, seed, n_null=600):
    width = hi - lo
    cap = math.log2((centre_range[1] - centre_range[0]) / width)
    pn, _ = null_fraction(lib, width, centre_range, n_null, seed)
    idx = hits_in(lib, lo, hi)
    res = dict(target=name, log10_interval=[lo, hi], width_dex=round(width, 4),
               null_centre_range=centre_range, multiplicity=mult, bit_cap=round(cap, 3),
               null_fraction_by_complexity={str(k): v for k, v in pn.items()},
               n_hits=int(len(idx)), hits=[])
    for i in idx[:40]:
        res['hits'].append(dict(expr=fmt(lib, i), log10=round(float(lib['logv'][i]), 4),
                                complexity=float(lib['comp'][i])))
    if len(idx):
        cstar = float(lib['comp'][idx[0]])
        p = pn[min(k for k in pn if k >= cstar - 1e-9)]
        res['lowest_complexity'] = cstar
        res['p_null_at_cstar'] = p
        res['surplus_bits'] = round(bits_for(p, mult, cap), 3)
    else:
        res['lowest_complexity'] = None
        res['surplus_bits'] = None
    return res


# ---------------- frozen targets (from tolerance_scan.json, profiled m in {15,16}) --------
TARGETS = dict(T0=(-24.76, -24.42), T2=(-28.925, -28.71), R=(3.95, 4.505))
NULL_RANGE = dict(T=(-33.0, -11.9), R=(1.0, 7.0))
DIM_T = (0, 0, -2); DIM_0 = (0, 0, 0); DIM_ACC = (1, 0, -2)
MULT = 6        # 3 targets x 2 tiers, per footing (footings reported separately, never pooled)
PASS_BITS = 10.0


def reduce_key(names, sk, footing):
    """Substitute the forced identities; return (exponent key over G,c,H0,Omega_L,hbar,m_p,m_e,
    numeric log10 factor).  rho_c = 3H0^2/8piG, rho_DE = Omega_L rho_c, Lambda = 3 Omega_L H0^2/c^2,
    a0 = c H0 Omega_L^(1/2 if canonical) / Z."""
    base = ['G', 'c', 'H0', 'Om', 'hbar', 'm_p', 'm_e']
    k = dict.fromkeys(base, Fr(0)); num = 0.0
    for n, e2 in zip(names, sk):
        e = Fr(int(e2), 2)
        if not e:
            continue
        if n in ('G', 'c', 'H0', 'hbar', 'm_p', 'm_e'):
            k[n] += e
        elif n in ('rho_c', 'rho_DE'):
            k['H0'] += 2 * e; k['G'] -= e; num += float(e) * math.log10(3 / (8 * math.pi))
            if n == 'rho_DE':
                k['Om'] += e
        elif n == 'Lambda':
            k['H0'] += 2 * e; k['c'] -= 2 * e; k['Om'] += e; num += float(e) * math.log10(3)
        elif n == 'a0':
            k['c'] += e; k['H0'] += e; num -= float(e) * math.log10(math.sqrt(32 * math.pi / 3))
            if footing == 'canonical':
                k['Om'] += e / 2
    return tuple(str(k[b]) for b in base), num


def gate_b(deco):
    """Atomos Gate B on the decoration: Z, pi, 3 carry registry provenance; a bare power of 2 is the
    one allowed free O(1) number.  Leaves are forced by construction."""
    e2 = int(deco[0])
    n_free = 1 if e2 != 0 else 0
    return n_free <= 1, n_free


def gate_bc(lib, idxT0, idxT2, idxR, footing):
    """Gates B and C on the hit lists (frozen rule 5).  C passes if one reduced skeleton hits both
    T0 and T2 with B-passing decorations, or an R hit equals a T0 hit / a T2 hit (same library)."""
    def info(i):
        sk = lib['sk'][lib['isk'][i]]; de = lib['dex'][lib['ideco'][i]]
        key, _ = reduce_key(lib['names'], sk, footing)
        okb, nf = gate_b(de)
        return key, okb, float(lib['logv'][i])
    T0 = [info(i) for i in idxT0]; T2 = [info(i) for i in idxT2]
    keys0 = {k for k, b, _ in T0 if b}; keys2 = {k for k, b, _ in T2 if b}
    shared = sorted(keys0 & keys2)
    nb0 = sum(b for _, b, _ in T0); nb2 = sum(b for _, b, _ in T2)
    return dict(n_T0_hits_B_pass=int(nb0), n_T2_hits_B_pass=int(nb2),
                shared_reduced_skeletons=[list(s) for s in shared[:20]],
                C_pass_same_skeleton=bool(shared))


def controls():
    out = {}
    # P1: planted a0, a0 leaf removed, +-5 % (atomos' a0 tolerance): must return c*H0/Z exactly
    for footing in ('alt', 'canonical'):
        lib = library(CORE, footing, DIM_ACC, exclude=('a0',))
        t = math.log10(A0[footing]); lo, hi = t + math.log10(0.95), t + math.log10(1.05)
        idx = hits_in(lib, lo, hi)
        exact = math.log10(C * H0 / math.sqrt(32 * math.pi / 3))
        top = [dict(expr=fmt(lib, i), log10=round(float(lib['logv'][i]), 6), complexity=float(lib['comp'][i]))
               for i in idx[:12]]
        kernel_found = any(abs(lib['logv'][i] - exact) < 1e-9 and lib['comp'][i] <= 4 for i in idx)
        # for the canonical footing the kernel carries sqrt(Omega_L): c*H0*sqrt(rho_DE/rho_c)/Z
        exact_can = math.log10(C * H0 * math.sqrt(OMEGA_L) / math.sqrt(32 * math.pi / 3))
        kernel_can = any(abs(lib['logv'][i] - exact_can) < 1e-9 and lib['comp'][i] <= 5 for i in idx)
        out[f'P1_planted_a0_{footing}'] = dict(
            n_hits=int(len(idx)), lowest=top,
            cH0_over_Z_at_C_le_4=bool(kernel_found), cH0_sqrtOmegaL_over_Z_at_C_le_5=bool(kernel_can),
            PASS=bool(kernel_found if footing == 'alt' else kernel_can))
    # P2: planted tidal scale 4 pi G rho_DE (= Lambda c^2 / 2) with T0's frozen width
    for footing in ('canonical', 'alt'):
        lib = library(CORE, footing, DIM_T)
        t = math.log10(4 * math.pi * G * RHO_DE); w = TARGETS['T0'][1] - TARGETS['T0'][0]
        r = read_target(lib, 'plant_4piGrhoDE', t - w / 2, t + w / 2, NULL_RANGE['T'], MULT, 11)
        found = any(abs(h['log10'] - round(t, 4)) < 2e-4 for h in r['hits']) or any(
            abs(lib['logv'][i] - t) < 1e-9 for i in hits_in(lib, t - w / 2, t + w / 2))
        r['plant_recovered'] = bool(found); r['PASS'] = bool(found)
        out[f'P2_planted_tidal_{footing}'] = r
    # S1: scrambled targets -- T0's frozen width, centres moved by random offsets; must NOT certify
    rng = np.random.default_rng(20261209)
    w = TARGETS['T0'][1] - TARGETS['T0'][0]
    for tier, names in (('core', CORE), ('extended', EXT)):
        lib = library(names, 'canonical', DIM_T)
        bits = []
        for k in range(20):
            off = rng.choice([-1, 1]) * rng.uniform(0.5, 6.0)
            c0 = 0.5 * sum(TARGETS['T0']) + off
            r = read_target(lib, f'scr{k}', c0 - w / 2, c0 + w / 2, NULL_RANGE['T'], MULT, 100 + k)
            bits.append(r['surplus_bits'])
        nb = [b for b in bits if b is not None]
        out[f'S1_scrambled_{tier}'] = dict(bits=bits, n_with_hit=len(nb),
                                           max_bits=(max(nb) if nb else None),
                                           PASS=bool(all(b < PASS_BITS for b in nb)))
    json.dump(out, open(os.path.join(HERE, 'controls.json'), 'w'), indent=1)
    for k, v in out.items():
        print(k, 'PASS' if v['PASS'] else 'FAIL', {kk: vv for kk, vv in v.items() if kk in (
            'lowest', 'n_hits', 'surplus_bits', 'bits', 'max_bits', 'n_with_hit', 'hits')} if k.startswith(('P1', 'S1')) else
            dict(n_hits=v['n_hits'], bits=v['surplus_bits'], first=v['hits'][:3]))


def real():
    out = {}
    for footing in ('canonical', 'alt'):
        out[footing] = {}
        for tier, names in (('core', CORE), ('extended', EXT)):
            libT = library(names, footing, DIM_T)
            lib0 = library(names, footing, DIM_0)
            res = {}
            for k, (name, lib, rng_) in enumerate((('T0', libT, NULL_RANGE['T']), ('T2', libT, NULL_RANGE['T']),
                                                   ('R', lib0, NULL_RANGE['R']))):
                lo, hi = TARGETS[name]
                res[name] = read_target(lib, name, lo, hi, rng_, MULT, 7000 + k)
                r = res[name]
                print(f"{footing:9s} {tier:8s} {name:2s} hits={r['n_hits']:6d} Cmin={r['lowest_complexity']} "
                      f"bits={r['surplus_bits']} cap={r['bit_cap']}  first: "
                      + '; '.join(f"{h['expr']} [{h['log10']}, C{h['complexity']}]" for h in r['hits'][:3]))
            bc = gate_bc(libT, hits_in(libT, *TARGETS['T0']), hits_in(libT, *TARGETS['T2']), None, footing)
            rhits = hits_in(lib0, *TARGETS['R'])
            bc['n_R_hits_B_pass'] = int(sum(gate_b(lib0['dex'][lib0['ideco'][i]])[0] for i in rhits))
            # quotient route: does any B-passing T0 hit / B-passing T2 hit land in R? (exact pairwise)
            v0 = np.array([libT['logv'][i] for i in hits_in(libT, *TARGETS['T0'])])
            v2 = np.array([libT['logv'][i] for i in hits_in(libT, *TARGETS['T2'])])
            bc['n_T0_T2_pairs'] = int(len(v0) * len(v2))
            res['gates_BC'] = bc
            print(f"   gates B/C: {bc['n_T0_hits_B_pass']} T0 and {bc['n_T2_hits_B_pass']} T2 hits pass B; "
                  f"shared reduced skeletons: {len(bc['shared_reduced_skeletons'])} -> C {'PASS' if bc['C_pass_same_skeleton'] else 'FAIL'}")
            res['library_size_T'] = int(len(libT['logv'])); res['library_size_R'] = int(len(lib0['logv']))
            res['skeletons_T'] = int(len(libT['sk'])); res['skeletons_R'] = int(len(lib0['sk']))
            res['log10_reach_T'] = [round(float(libT['logv'].min()), 3), round(float(libT['logv'].max()), 3)]
            out[footing][tier] = res
    json.dump(out, open(os.path.join(HERE, 'real_read.json'), 'w'), indent=1)


if __name__ == '__main__':
    np.seterr(all='ignore')     # macOS Accelerate matmul raises spurious FP warnings (paths would leak into logs)
    _l = library(EXT, 'canonical', DIM_T)
    assert np.all(np.isfinite(_l['logv'])) and np.all(np.isfinite(deco_table()[1])), 'non-finite library value'
    {'controls': controls, 'real': real}[sys.argv[1]]()
