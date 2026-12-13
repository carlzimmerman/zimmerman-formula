#!/usr/bin/env python3
"""Summarise a click run: python3 click_report.py --run NAME. Read-only."""
import argparse, json, os, collections
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(os.path.dirname(HERE), os.environ.get('CLICK_RUNS', 'click_runs'))
ap = argparse.ArgumentParser(); ap.add_argument('--run', required=True); a = ap.parse_args()
rd = os.path.join(RUNS, a.run)
def rows(n):
    p = os.path.join(rd, n)
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []
prog, hof, qw = rows('progress.jsonl'), rows('hall_of_fame.jsonl'), rows('qwen.jsonl')
if not prog: raise SystemExit('no progress yet')
print(f"run {a.run}: {prog[-1]['gen'] + 1} generations, {prog[-1]['evals']} formulas evaluated, "
      f"Qwen {sum('formula' in q for q in qw)} parsed / {len(qw)} calls")
last = {}
for h in hof: last[h['key']] = h
print("\nCurrent best per target|footing (lower is better; 'sealed' = never-seen third; fam = family-mean model, the bar to beat; law = R 1):")
print(f"{'target|footing':22s} {'search':>7s} {'null':>7s} {'sealed':>7s} {'fam':>7s} {'law':>7s}  CLICK?  formula")
passk = {}
for k in sorted(last):
    h = last[k]
    passk[k] = (h['sealed'] < h['sealed_family_means'] and h['search'] < 0.8 * h['null_search']
             and all(abs(z) < 2 for z in h['sealed_family_z'].values()))
for k in sorted(last):
    h = last[k]; tg = k.split('|')[0]
    click = passk.get(tg + '|canonical') and passk.get(tg + '|alt')   # must pass on BOTH footings, each on its own
    print(f"{k:22s} {h['search']:7.3f} {h['null_search']:7.3f} {h['sealed']:7.3f} {h['sealed_family_means']:7.3f} {h['sealed_law_alone']:7.3f}  "
          f"{'YES' if click else ('1/2' if passk[k] else 'no '):3s}   log10R = {h['a']:+.3f} {h['b']:+.3f}*[{h['formula']}]")
good = [q for q in qw if 'score' in q]
if good:
    print("\nBest Qwen 4 card crossings so far (search score):")
    for q in sorted(good, key=lambda q: q['score'])[:5]:
        print(f"  {q['score']:.3f} {q['key']} {'+'.join(q['cards'])}: {q['formula']}\n        why: {q['why'][:140]}")
print("\nCLICK = passes on both footings separately. 1/2 = passes on this footing only. A click is a CANDIDATE for a frozen lane, not a result.")
