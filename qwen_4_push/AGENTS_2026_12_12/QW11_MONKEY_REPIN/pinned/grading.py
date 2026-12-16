#!/usr/bin/env python3
"""grading -- ONE implementation of the frozen click rule and the gates-passed key.

Both engines (`click_engine_v3.py`, `action_engine_v3.py`) and both reports import this
module, so the grader cannot drift from the report (the audit's defect 3: v2's report tested
`sealed < family_means AND search < 0.8*null_search AND |z| < 2`, omitted `sealed < law_alone`
and never computed a sealed null score).

FROZEN_CRITERIA §4, on EACH footing, with no wall:
    (A) sealed < law_alone          (R = 1, a = b = 0, not fitted)
    (B) sealed < family_means       (search-half per-family weighted mean applied to sealed)
    (C) sealed < 0.8 * null_SEALED  (null genome's own (a,b), shuffled sealed y; None => FAIL)
    (D) every family |z_k| <= 2     (z_k = mean(r_k) * sqrt(n_k) on the sealed rows)
Non-sealable families (<3 rows) cannot enter (A)-(D): G13a by its level test, G2 by its band
test.  A target clicks only if every family passes on BOTH footings.  A click is a CANDIDATE
for a frozen lane, never a result.  Adopts nothing; changes no gate word.
"""
import json, math, os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
import qwenlib_pinned as Q

VARS = ['lMb', 'lSig', 'lyN', 'lVb', 'lrta', 'lz1', 'fg']
VAR_DOC = {'lMb': 'log10 baryon mass [Msun]', 'lSig': 'log10 baryon surface density [Msun/pc^2]',
           'lyN': 'log10 Newtonian acceleration / a0', 'lVb': 'log10 baryonic velocity [km/s]',
           'lrta': 'log10 radius / turnaround radius', 'lz1': 'log10(1+z)',
           'fg': 'gas fraction M_gas/M_b, linear 0..1 (measured SPARC/HUD, stated SLACS/G2, one flagged family constant elsewhere)'}

# gates of the record that this lane grades (FROZEN_CRITERIA §5)
GATES = {'G13a': ['G13a'], 'G2': ['G2'], 'G10c': ['HUD-G10c'],
         'G11a': ['KiDS-G11a', 'KiDS-ISO'], 'CENTRES': ['SLACS', 'X-COP']}
GATE_ORDER = ['G13a', 'G2', 'G10c', 'G11a', 'CENTRES']
DATUM_FAMS = ('G13a', 'G2')          # <3 rows: never sealed, graded by their own datum


class Tab:
    """One footing's rows, with the lab's six variables + fg."""
    def __init__(self, rows, meta):
        self.rows = rows; self.meta = meta
        self.names = np.array([r['name'] for r in rows])
        self.fam = np.array([r['set'] for r in rows])
        self.kind = np.array([r.get('kind', 'gauss') for r in rows])
        self.y = np.log10([r['R'] for r in rows]).astype(float)
        self.e = np.array([r['sig'] for r in rows], float)
        self.X = np.array([[math.log10(r['Mb_tot']), math.log10(r['Sigma_b']), math.log10(r['yN']),
                            math.log10(r['V_b']), math.log10(r['r_over_rta']),
                            math.log10(1 + r['z']), float(r['fg'])] for r in rows], float)
        self.sig2 = self.e ** 2 + Q.SINT ** 2
        # gate rows (G13a level, G2 band) are never training rows: the search must not fit the
        # datum it will be graded on (DEPARTURES D1)
        self.train = ~np.isin(self.kind, ('level', 'band'))


def load(path=None):
    p = path or os.path.join(HERE, 'data_v3.json')
    d = json.load(open(p)); meta = d['meta']
    return {f: Tab(d[f], meta) for f in Q.FOOTINGS}, meta


# ---------------------------------------------------------------- scoring primitives
def fmask(tab, fam):
    return tab.fam == fam


def mean_fam_chi2(pred, tab, masks):
    """mean over families of mean((y-pred)^2/sigma^2); sigma^2 = sig^2 + SINT^2 (frozen)."""
    vals = []
    for k, m in masks.items():
        if m.sum() == 0:
            continue
        r2 = (tab.y[m] - pred[m]) ** 2 / tab.sig2[m]
        vals.append(float(np.mean(r2)))
    return float(np.mean(vals)) if vals else float('nan')


def law_alone(tab, masks):
    return mean_fam_chi2(np.zeros(len(tab.y)), tab, masks)


def family_mean_bar(tab, masks, split):
    """(B): per family, mu = weighted mean of y on the SEARCH half; score the SEALED rows
    against mu.  Uses no fitted candidate parameter."""
    vals = []
    for k, m in masks.items():
        sm = m & split; qm = m & (~split)
        if sm.sum() == 0 or qm.sum() == 0:
            continue
        w = 1.0 / tab.sig2[qm]
        mu = float(np.sum(w * tab.y[qm]) / np.sum(w))
        vals.append(float(np.mean((tab.y[sm] - mu) ** 2 / tab.sig2[sm])))
    return float(np.mean(vals)) if vals else float('nan')


def fam_z(tab, masks, split, pred):
    """(D): per family sealed mean residual in sigma, scaled by sqrt(n)."""
    out = {}
    for k, m in masks.items():
        sm = m & split
        if sm.sum() == 0:
            continue
        r = (tab.y[sm] - pred[sm]) / np.sqrt(tab.sig2[sm])
        out[k] = float(np.mean(r) * math.sqrt(sm.sum()))
    return out


def decide(sealed, law, fam, null_sealed, z):
    """The frozen decision, from components only.  ONE place where the four tests live.
    C fails when the null's sealed score is absent (it is never allowed to pass by default)."""
    A = bool(np.isfinite(sealed) and np.isfinite(law) and sealed < law)
    B = bool(np.isfinite(sealed) and np.isfinite(fam) and sealed < fam)
    C = bool(null_sealed is not None and np.isfinite(sealed) and np.isfinite(null_sealed)
             and sealed < 0.8 * null_sealed)
    D = bool(z) and all(abs(v) <= 2.0 for v in z.values())
    return dict(A_sealed_lt_law=A, B_sealed_lt_fammean=B, C_sealed_lt_08_nullsealed=C,
                D_family_z_ok=D, pass_=bool(A and B and C and D))


def v2_rule(sealed, fam, search, null_search, z):
    """What click_report.py (v2) actually tested — kept ONLY so a twin can show it passing
    where the frozen rule fails.  Not used to grade anything."""
    return bool(sealed < fam and search < 0.8 * null_search and all(abs(v) < 2 for v in z.values()))


def sealed_rule(tab, f, families, pred, split, perm, null_pred=None):
    """The full frozen rule on one footing.  Returns every component, never a bare bool."""
    masks = {k: fmask(tab, k) for k in families}
    sealable = [k for k in families if (masks[k] & split).sum() > 0]
    ms = {k: masks[k] for k in sealable}
    n_sealed = {k: int((masks[k] & split).sum()) for k in sealable}
    S = mean_fam_chi2(pred, tab, ms) if sealable else float('nan')
    law = law_alone(tab, ms) if sealable else float('nan')
    fam = family_mean_bar(tab, ms, split) if sealable else float('nan')
    z = fam_z(tab, ms, split, pred) if sealable else {}
    if null_pred is not None and sealable:
        ynull = tab.y[perm]                      # within-family shuffle (frozen)
        null_S = mean_fam_chi2(null_pred, _with_y(tab, ynull), ms)
    else:
        null_S = None
    dec = decide(S, law, fam, null_S, z) if sealable else dict(
        A_sealed_lt_law=False, B_sealed_lt_fammean=False, C_sealed_lt_08_nullsealed=False,
        D_family_z_ok=False, pass_=False)
    return dict(footing=f, sealed=S, law_alone=law, family_means=fam, null_sealed=null_S,
                family_z=z, n_sealed=n_sealed, **dec)


class _with_y:
    """A read-only Tab view with y replaced (the null's shuffled ratios)."""
    def __init__(self, tab, y):
        self.y = y; self.sig2 = tab.sig2; self.fam = tab.fam


def datum_tests(tab, f, families, pred):
    """The non-sealable families' own frozen tests (FROZEN_CRITERIA §4b)."""
    out = {}
    meta = tab.meta
    if 'G13a' in families:
        m = fmask(tab, 'G13a'); lev = meta['g13a'][f]
        idx = np.where(m)[0]
        if len(idx) != 1:
            out['G13a'] = dict(passed=False, error=f'n rows {len(idx)}')
        else:
            p = float(pred[idx[0]]); z = (p - lev['level']) / lev['sig']
            out['G13a'] = dict(pred_log10R=p, level=lev['level'], sig=lev['sig'], z=float(z),
                               Z_printed=lev['Z_printed'], passed=bool(abs(z) <= 2.0))
    if 'G2' in families:
        m = fmask(tab, 'G2'); idx = np.where(m)[0]
        br = meta['g2_band_R'][f]; x = float(pred[idx[0]]) if len(idx) else float('nan')
        xhi = math.log10(br['R_hi'])
        # the band is closed at the floor; a numerical 0 (the law's own prediction) must count as
        # the floor, not as -1e-12 outside it (DEPARTURES D8)
        TOL = 1e-9
        out['G2'] = dict(pred_log10R=x, R_hi=br['R_hi'], half_dex=br['half_dex'],
                         band_chi=float(Q.band_chi(x, f)),
                         passed=bool(-TOL <= x <= xhi + TOL))
    return out


def target_status(tabs, f, families, pred, split, perm, null_pred=None, pred_raw=None):
    st = sealed_rule(tabs[f], f, families, pred, split, perm, null_pred)
    dt = datum_tests(tabs[f], f, families, pred if pred_raw is None else pred_raw)
    st['datum'] = dt
    st['has_sealable'] = bool(st['n_sealed'])
    st['pass_all'] = bool((st['pass_'] or not st['n_sealed']) and all(d['passed'] for d in dt.values()))
    return st


def click_word(status_can, status_alt):
    return bool(status_can['pass_all'] and status_alt['pass_all'])


# ---------------------------------------------------------------- gates-passed key (spec §2)
def gate_card(tabs, preds, splits, perms, null_preds, on_target_families=None, preds_raw=None):
    """Grade the FIVE record gates for one candidate, per footing, out-of-sample where the
    candidate's target did not contain the gate's families (the card says so).
    `preds` are the rescaled (a,b) predictions for the sealed tests; `preds_raw` (the genome's
    own output) for the absolute datum tests — DEPARTURES D1."""
    card = {}; passed = {}
    for g in GATE_ORDER:
        fams = GATES[g]
        per = {}
        for f in Q.FOOTINGS:
            st = target_status(tabs, f, fams, preds[f], splits[f], perms[f], null_preds[f],
                               pred_raw=None if preds_raw is None else preds_raw[f])
            st['out_of_sample'] = bool(on_target_families is not None and
                                       not set(fams) <= set(on_target_families))
            per[f] = st
        passed[g] = bool(per['canonical']['pass_all'] and per['alt']['pass_all'])
        card[g] = dict(per_footing=per, passed=passed[g])
    card['gates_passed'] = sum(1 for g in GATE_ORDER if passed[g])
    return card


def sparc_control(tabs, preds_raw):
    """No regression on the SPARC control family: chi2(candidate, RAW) <= chi2(law) both
    footings.  The line is the record's own law on these rows (FROZEN_CRITERIA §2c C6);
    raw because 'no regression' means the genome's own prediction keeps SPARC at R = 1."""
    out = {}
    for f in Q.FOOTINGS:
        m = {'SPARC': fmask(tabs[f], 'SPARC')}
        c = mean_fam_chi2(preds_raw[f], tabs[f], m); lw = law_alone(tabs[f], m)
        out[f] = dict(chi2=c, law=lw, ok=bool(np.isfinite(c) and c <= lw))
    return dict(per_footing=out, ok=bool(out['canonical']['ok'] and out['alt']['ok']))


def summarise_targets(tabs, f, families, pred, split, perm, null_pred=None):
    """Compact per-family status used by the reports."""
    st = target_status(tabs, f, families, pred, split, perm, null_pred)
    return dict(sealed=st['sealed'], law=st['law_alone'], fam=st['family_means'],
                null_sealed=st['null_sealed'], z=st['family_z'],
                A=st['A_sealed_lt_law'], B=st['B_sealed_lt_fammean'],
                C=st['C_sealed_lt_08_nullsealed'], D=st['D_family_z_ok'],
                datum={k: dict(passed=v['passed'], **{kk: vv for kk, vv in v.items() if kk != 'passed'})
                       for k, v in st['datum'].items()},
                pass_=st['pass_all'])
