#!/usr/bin/env python3
"""action_report_v3 -- read-only report for action_runs/a2.

Prints the full frozen rule per target (both footings), the sealed null score (the live a1
engine stored it but the click test skipped it when it was None), the gates-passed card, the
form-B == law control from run_config, and the best candidates.
A click is a CANDIDATE for a frozen lane, never a result.  Adopts nothing; changes no gate word.

Usage: python3 action_report_v3.py --run a2 [--runs-dir DIR] [--top 10]
"""
import argparse, json, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'QW_MONKEY_LAB'))
sys.path.insert(0, HERE)
import grading as G

ap = argparse.ArgumentParser(); ap.add_argument('--run', required=True)
ap.add_argument('--runs-dir', default=os.path.join(LAB, 'action_runs')); ap.add_argument('--top', type=int, default=10)
a = ap.parse_args(); rd = os.path.join(a.runs_dir, a.run)


def rows(n):
    p = os.path.join(rd, n)
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []


prog, hof, qw = rows('progress.jsonl'), rows('hall_of_fame.jsonl'), rows('qwen.jsonl')
cfg = json.load(open(os.path.join(rd, 'run_config.json'))) if os.path.exists(os.path.join(rd, 'run_config.json')) else {}
stt = None
try:
    import pickle
    stt = pickle.load(open(os.path.join(rd, 'state.pkl'), 'rb'))
except Exception:
    pass
if stt:
    print(f"run {a.run}: generation {stt['gen']}, {stt['evals']} genomes derived, "
          f"Qwen {sum('F' in q for q in qw)} / {len(qw)} calls")
else:
    print(f"run {a.run}: " + (f"{prog[-1]['gen'] + 1} generations, {prog[-1]['evals']} genomes derived" if prog else "no progress yet"))
print("footings: " + json.dumps(cfg.get('footings', {})))
print("click rule: " + str(cfg.get('click_rule')))
if 'controls' in cfg:
    mx = max(abs(v['form_B'] - v['law']) for v in cfg['controls'].values())
    print(f"C-control form_B == law on every target|footing: max |d| = {mx:.3e} over {len(cfg['controls'])} cells "
          f"({'PASS' if mx < 1e-4 else 'FAIL'})")
    bad = [k for k, v in cfg['controls'].items() if abs(v['form_B'] - v['law']) >= 1e-4]
    if bad:
        print("   cells failing the 1e-4 bar: " + json.dumps(bad))

# ---- re-grade every entry from its F string with the current grading code (DEPARTURES D8:
# the G2 band's closed floor carries a 1e-9 numerical tolerance; entries stored before that
# fix show 'G2': false for form-B-like laws because their raw prediction is -1e-12) ----
import action_engine_v3 as AE
D, tabs, meta = AE.load()
for e in hof:
    try:
        _, info = AE.derive(('sym', e['F']))
        preds = {}
        for f in AE.FOOTINGS:
            p = AE.pred_vec(info, D, f)
            preds[f] = p if p is not None else np.full(len(D[f]['R']), np.nan)
        fams = AE.TARGET_FAMS[e['target']]
        card = G.gate_card(tabs, preds, {f: np.array(stt['split'][f]) for f in AE.FOOTINGS},
                           {f: np.array(stt['shuffle'][f]) for f in AE.FOOTINGS},
                           {f: preds[f] for f in AE.FOOTINGS},
                           on_target_families=fams, preds_raw=preds)
        e['gates_passed_re'] = card['gates_passed']
        e['gates_re'] = {g: card[g]['passed'] for g in G.GATE_ORDER}
        e['sparc_re'] = G.sparc_control(tabs, preds)['ok']
    except Exception:
        e['gates_passed_re'] = e['gates_passed']; e['gates_re'] = {}; e['sparc_re'] = e['sparc']['ok']
print("\n(each entry re-graded from its F string; 'stored' is what the engine wrote at the time)")

print("\nBest per target (search = worse-footing search chi2; sealed/law/fam/null = per footing):")
for e in hof:
    print(f"\n[{e['target']}] gen {e['gen']}  search {e['search']:.3f}  null_search {e['null_search']:.3f}  "
          f"wall {e['wall']}  gates {e.get('gates_passed_re', e['gates_passed'])}/5 "
          f"({','.join(g for g, v in (e.get('gates_re') or {}).items() if v) or '-'}; stored {e['gates_passed']}/5)  "
          f"CLICK={e['click']}  sparc_ok={e.get('sparc_re', e['sparc']['ok'])}")
    print(f"   F(z,q) = {e['F']}")
    for f in ('canonical', 'alt'):
        z = e['family_z'][f] or {}
        print(f"   {f:9s} sealed {e['sealed'][f]:.3f}  law {e['law'][f]:.3f}  fam {e['fam'][f]:.3f}  "
              f"null {e['null_sealed'][f] if e['null_sealed'][f] is None else round(e['null_sealed'][f],3)}  "
              f"A={e['A'][f]} B={e['B'][f]} C={e['C'][f]} D={e['D'][f]}  pass={e['pass_'][f]}  "
              f"z {json.dumps({k: round(v,2) for k, v in z.items()})}  datum {json.dumps(e['datum'][f])}")

print("\nCANDIDATE RANKING (gates passed, then SPARC no-regression, then worse-footing search chi2):")
rank = sorted(hof, key=lambda e: (-e.get('gates_passed_re', e['gates_passed']),
                                  not e.get('sparc_re', e['sparc']['ok']), e['search']))
for e in rank[:a.top]:
    print(f"  gates {e.get('gates_passed_re', e['gates_passed'])}/5 "
          f"({','.join(g for g, v in (e.get('gates_re') or {}).items() if v) or '-'}) "
          f"sparc_ok={e.get('sparc_re', e['sparc']['ok'])} search {e['search']:.3f} "
          f"{'CLICK-CANDIDATE' if e['click'] else 'no'}  [{e['target']}] F = {e['F'][:110]}")
print(f"\nCLICK-CANDIDATES: {sum(1 for e in hof if e['click'])} of {len(hof)} hall entries.")
print("A click is a CANDIDATE for a frozen lane, never a result.  No gate word moves.")
