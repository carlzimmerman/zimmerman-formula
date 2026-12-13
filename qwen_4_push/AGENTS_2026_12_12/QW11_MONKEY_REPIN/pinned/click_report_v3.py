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

# ---- re-check every stored entry against the frozen decision
bad = 0
for h in hof:
    d = G.decide(h['sealed'], h['law_alone'], h['family_means'], h['null_sealed'], h['family_z'])
    if (d['pass_'] and not h['pass_this_footing']) or (not d['pass_'] and h['pass_this_footing']):
        bad += 1
print(f"\nentries: {len(hof)}; engine/report rule mismatches: {bad}")

print("\nCurrent best per target|footing (lower is better; sealed = never-seen third;")
print("law = R 1; fam = family-mean model; null = the null's SEALED score):")
hdr = f"{'target|footing':20s} {'search':>7s} {'sealed':>7s} {'law':>7s} {'fam':>7s} {'null':>7s} {'A':>2s}{'B':>2s}{'C':>2s}{'D':>2s}  gates datum formula"
print(hdr)
for k in sorted(last):
    h = last[k]
    ns = 'None' if h['null_sealed'] is None else f"{h['null_sealed']:7.3f}"
    print(f"{k:20s} {h['search']:7.3f} {h['sealed']:7.3f} {h['law_alone']:7.3f} {h['family_means']:7.3f} {ns:>7s} "
          f"{'Y' if h['A'] else 'n'}{'Y' if h['B'] else 'n'}{'Y' if h['C'] else 'n'}{'Y' if h['D'] else 'n'}  "
          f"{h['gates_passed']}/5  {json.dumps({k2: v['passed'] for k2, v in h['datum'].items()})}  "
          f"log10R = {h['a']:+.3f} {h['b']:+.3f}*[{h['formula']}]")

# ---- both-footings candidates: same formula string on both footings of a target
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
print("A click is a CANDIDATE for a frozen lane, never a result.  No gate word moves.")
if 'law_genome_ctrl' in cfg:
    print("\nC8 law-genome control (R=1): SPARC law-alone chi2 per target|footing was written at creation;")
    print("   the law's own sealed score equals the law-alone column exactly by construction (a=b=0).")
