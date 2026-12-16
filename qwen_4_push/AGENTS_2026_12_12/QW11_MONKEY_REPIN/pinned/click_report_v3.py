#!/usr/bin/env python3
"""click_report_v3 -- read-only report for a click_runs_v3 run.

Prints the FULL frozen rule (all four tests, both footings, with the sealed null score), the
gates-passed card, and the both-footings candidates.  Re-checks every stored entry against
`grading.decide` so a drift between engine and report cannot go unnoticed (v2's report tested
a different rule from its criteria: AUDIT_2026_12_13 defect 3).

Usage: python3 click_report_v3.py --run v3 [--runs-dir DIR] [--top 12]
A click is a CANDIDATE for a frozen lane, never a result.  Adopts nothing; changes no gate word.
"""
import argparse, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'QW_MONKEY_LAB'))
sys.path.insert(0, HERE)
import grading as G

ap = argparse.ArgumentParser()
ap.add_argument('--run', required=True)
ap.add_argument('--runs-dir', default=os.path.join(LAB, 'click_runs_v3'))
ap.add_argument('--top', type=int, default=12)
a = ap.parse_args()
rd = os.path.join(a.runs_dir, a.run)


def rows(n):
    p = os.path.join(rd, n)
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []


prog, hof, qw = rows('progress.jsonl'), rows('hall_of_fame.jsonl'), rows('qwen.jsonl')
if not prog:
    raise SystemExit('no progress yet')
cfg = json.load(open(os.path.join(rd, 'run_config.json'))) if os.path.exists(os.path.join(rd, 'run_config.json')) else {}
print(f"run {a.run}: {prog[-1]['gen'] + 1} generations, {prog[-1]['evals']} formulas evaluated, "
      f"Qwen {sum('formula' in q for q in qw)} parsed / {len(qw)} calls")
print("footings: " + json.dumps(cfg.get('footings', {})))
print("targets:  " + json.dumps(cfg.get('targets', {})))
print("click rule: " + str(cfg.get('click_rule')))

last = {}
for h in hof:
    last[h['key']] = h

# ---- re-check every stored entry against the frozen decision (the A-D part), and the datum
bad = 0
for h in hof:
    d = G.decide(h['sealed'], h['law_alone'], h['family_means'], h['null_sealed'], h['family_z'])
    stored_ad = bool(h['A'] and h['B'] and h['C'] and h['D'])
    expect = bool(stored_ad and all(v['passed'] for v in h['datum'].values()))
    if d['pass_'] != stored_ad or h['pass_this_footing'] != expect:
        bad += 1
print(f"\nentries: {len(hof)}; engine/report rule mismatches: {bad}")
st = None
try:
    import pickle
    st = pickle.load(open(os.path.join(rd, 'state.pkl'), 'rb'))
except Exception:
    pass
if st:
    print(f"state.pkl: generation {st['gen']}, {st['evals']} formulas evaluated")

print("\nCurrent best per target|footing (lower is better; sealed = never-seen third;")
print("law = R 1; fam = family-mean model; null = the null's SEALED score):")
hdr = f"{'target|footing':20s} {'search':>7s} {'sealed':>7s} {'law':>7s} {'fam':>7s} {'null':>7s} {'A':>2s}{'B':>2s}{'C':>2s}{'D':>2s}  gates datum formula"
print(hdr)
for k in sorted(last):
    h = last[k]
    ns = 'None' if h['null_sealed'] is None else f"{h['null_sealed']:7.3f}"
    print(f"{k:20s} {h['search']:7.3f} {h['sealed']:7.3f} {h['law_alone']:7.3f} {h['family_means']:7.3f} {ns:>7s} "
          f"{'Y' if h['A'] else 'n'}{'Y' if h['B'] else 'n'}{'Y' if h['C'] else 'n'}{'Y' if h['D'] else 'n'}  "
          f"{h['gates_passed']}/5 {','.join(g for g, v in h['gates'].items() if v['passed']) or '-'}  "
          f"{json.dumps({k2: v['passed'] for k2, v in h['datum'].items()})}  "
          f"log10R = {h['a']:+.3f} {h['b']:+.3f}*[{h['formula']}]")

# ---- both-footings grade of ONE formula: each footing on its own fit and its own null ----
print("\nBOTH-FOOTINGS GRADE (single formula; other footing refit on its own search half and")
print("graded against its own null population; the click requires both footings):")
import numpy as np
import pickle
import click_engine_v3 as E


def other_footing(st, tabs, key, tree):
    tg, f = key.split('|'); f2 = 'alt' if f == 'canonical' else 'canonical'
    families = E.TARGET_DEFS[tg]
    split2 = np.array(st['split'][f2]); perm2 = np.array(st['shuffle'][f2])
    ab2 = E.fit_ab(tabs[f2], families, split2, tree)
    pred2 = E.pred_of(tree, ab2, tabs[f2].X)
    raw2 = E.ev(tree, tabs[f2].X)
    # the other footing's own null population: its best genome, refit on ITS shuffled search half
    key2 = f"{tg}|{f2}"
    best = None
    for nt in st['nulls'].get(key2, []):
        Xs = tabs[f2].X[~split2 & np.isin(tabs[f2].fam, families) & tabs[f2].train]
        ys = tabs[f2].y[perm2][~split2 & np.isin(tabs[f2].fam, families) & tabs[f2].train]
        es = tabs[f2].e[~split2 & np.isin(tabs[f2].fam, families) & tabs[f2].train]
        fs = tabs[f2].fam[~split2 & np.isin(tabs[f2].fam, families) & tabs[f2].train]
        if len(ys) == 0:
            break
        s, ab = E.score(nt, Xs, ys, es, fs)
        if best is None or s < best[0]:
            best = (s, nt, ab)
    if best is None:
        npred2 = None
    else:
        npred2 = E.pred_of(best[1], best[2], tabs[f2].X)
    st2 = G.target_status(tabs, f2, families, pred2, split2, perm2, npred2, pred_raw=raw2)
    return f2, st2, ab2


try:
    st = pickle.load(open(os.path.join(rd, 'state.pkl'), 'rb'))
except Exception:
    st = None
shown = 0
closest = []
if st:
    for h in sorted(hof, key=lambda e: -e['gates_passed'])[:max(a.top, 12)]:
        key = h['key']
        try:
            tree = E.parse_expr(h['formula'])
        except Exception:
            tree = None
        if tree is None:
            continue
        tabs2, meta2 = G.load()
        f2, st2, ab2 = other_footing(st, tabs2, key, tree)
        both = bool(h['pass_this_footing'] and st2['pass_all'])
        tests = sum(1 for v in (h['A'], h['B'], h['C'], h['D']) if v) + \
                sum(1 for v in (st2['A_sealed_lt_law'], st2['B_sealed_lt_fammean'],
                                st2['C_sealed_lt_08_nullsealed'], st2['D_family_z_ok']) if v) + \
                sum(1 for v in h['datum'].values() if v['passed']) + \
                sum(1 for v in st2['datum'].values() if v['passed'])
        closest.append((tests, h['target'], h['formula'], both, h))
        both = bool(h['pass_this_footing'] and st2['pass_all'])
        print(f"  {'CLICK-CANDIDATE' if both else 'no'} gates {h['gates_passed']}/5 [{h['target']}] {h['formula']}")
        print(f"      own {h['footing']:9s} pass={h['pass_this_footing']}  |  {f2:9s} pass={st2['pass_all']} "
              f"(sealed {st2['sealed']:.3f} law {st2['law_alone']:.3f} fam {st2['family_means']:.3f} "
              f"null {'None' if st2['null_sealed'] is None else round(st2['null_sealed'],3)} "
              f"A={st2['A_sealed_lt_law']} B={st2['B_sealed_lt_fammean']} C={st2['C_sealed_lt_08_nullsealed']} "
              f"D={st2['D_family_z_ok']} datum {json.dumps({k2: v['passed'] for k2, v in st2['datum'].items()})})")
        shown += 1
    if shown == 0:
        print("  no parseable candidates yet")
    if closest:
        print("\nCLOSEST TO A CLICK (A-D tests passed on both footings + datum cells; max 8 + datum cells):")
        for tests, tg, formula, both, h in sorted(closest, key=lambda z: -z[0])[:6]:
            print(f"  {tests} tests  gates {h['gates_passed']}/5 {'CLICK' if both else ''}  [{tg}] {formula}")

print("\nBOTH-FOOTINGS CANDIDATES (same formula on both footings; each footing graded on its own):")
cands = []
bytg = {}
for h in hof:
    bytg.setdefault(h['target'], {}).setdefault(h['formula'], {})[h['footing']] = h
for tg, fs in bytg.items():
    for formula, per in fs.items():
        if 'canonical' in per and 'alt' in per:
            c, al = per['canonical'], per['alt']
            cands.append(dict(target=tg, formula=formula, gates=c['gates_passed'],
                              sparc=c['sparc']['ok'] and al['sparc']['ok'],
                              worse=max(c['search'], al['search']), per=per,
                              click=bool(c['pass_this_footing'] and al['pass_this_footing']),
                              datum=dict(can=c['datum'], alt=al['datum'])))
cands.sort(key=lambda z: (-z['gates'], not z['sparc'], z['worse']))
if not cands:
    print("  none yet (a formula must appear as a new best on both footings; keep the run going)")
for c in cands[:a.top]:
    print(f"  gates {c['gates']}/5 sparc_ok={c['sparc']} worst_chi2={c['worse']:.3f} "
          f"{'CLICK-CANDIDATE' if c['click'] else 'no'}  [{c['target']}] {c['formula']}")
    for f in ('canonical', 'alt'):
        h = c['per'][f]
        print(f"      {f:9s} sealed {h['sealed']:.3f} < law {h['law_alone']:.3f}? "
              f"{'Y' if h['A'] else 'n'} | < fam {h['family_means']:.3f}? {'Y' if h['B'] else 'n'} | "
              f"< 0.8*null {'None' if h['null_sealed'] is None else round(0.8*h['null_sealed'],3)}? "
              f"{'Y' if h['C'] else 'n'} | z {json.dumps({k2: round(v,2) for k2, v in h['family_z'].items()})}")

print(f"\nCLICK-CANDIDATES: {sum(1 for c in cands if c['click'])} of {len(cands)} both-footings candidates.")

# ---- the audit's defect 3, measured on this run's own entries ----
n_v2 = n_v3 = n_v2_only = 0
examples = []
for h in hof:
    v2 = G.v2_rule(h['sealed'], h['family_means'], h['search'], h['null_search'], h['family_z'])
    v3 = bool(h['A'] and h['B'] and h['C'] and h['D'])
    n_v2 += v2; n_v3 += v3
    if v2 and not v3:
        n_v2_only += 1
        if len(examples) < 4:
            examples.append((h['key'], round(h['sealed'], 3), round(h['law_alone'], 3),
                             round(h['family_means'], 3),
                             None if h['null_sealed'] is None else round(h['null_sealed'], 3)))
print(f"\nV2-RULE vs V3-RULE on this run's own entries: v2's report rule passes {n_v2}, the frozen rule passes {n_v3}; "
      f"{n_v2_only} entries would be called a click by v2 but are rejected by the frozen rule.")
print("   component tally over all entries: "
      + ", ".join(f"{k} {sum(1 for h in hof if h[k])}/{len(hof)}" for k in ('A', 'B', 'C', 'D')))
for k, s_, lw, fm, ns in examples:
    print(f"    {k}: sealed {s_} vs law {lw}, fam {fm}, 0.8*null_sealed {None if ns is None else round(0.8*ns,3)}")
print("A click is a CANDIDATE for a frozen lane, never a result.  No gate word moves.")
if 'law_genome_ctrl' in cfg:
    print("\nC8 law-genome control (R=1): SPARC law-alone chi2 per target|footing was written at creation;")
    print("   the law's own sealed score equals the law-alone column exactly by construction (a=b=0).")
