"""HEQ5B side B: score of CXC2 for every tuned case. Also, no vote: excess counted too; gas read at the measured 209/194 kpc; 0.125 for the peak error."""
import json, glob
OBS = ((.31, .085), (.18, .078))
def chi(r, two=False, fixed=False, err=.195):
    e = r['map50']; gas = e['fixedgas'] if fixed else e['atgas']; dk = [e['gal'][i] - gas[i] for i in (0, 1)]
    cm = min(sum((abs if two else lambda x: max(0, x))(o - k / u) ** 2 / s ** 2 for (o, s), k in zip(OBS, dk)) for u in (1.83, 3.1))
    f = [e['d'][i] / e['s'][i] for i in (0, 1)]; return cm, sum((q / err) ** 2 for q in f), f, dk
w = lambda cm, cp: 'SHUT' if cm + cp >= 34.6 else 'WINDOW' if cm + cp < 16.3 and cm < 11.8 else 'CANNOT TELL'
R = []
for f in glob.glob('runs_b/FINAL_*.json'):
    r = json.load(open(f)); a = r['args'].split(); g = lambda k, d: a[a.index(k) + 1] if k in a else d
    rule = 'plain' if '--plain' in a else 'plainlate' if '--plainlate' in a else 'page'; R.append((rule, g('--res', '1') + '/' + g('--mesh', '160'), float(g('--b', 0)), float(g('--tau', 1e9)), r))
for rule, res, b, tau, r in sorted(R, key=lambda q: q[:4]):
    lab = '%-9s %-8s b %3.0f tau %-5s' % (rule, res, 1000 * b, 'none' if tau > 1e8 else '%g' % tau)
    if not (r['fits'] and r['scene']): print(lab, 'NO SCENE; tries', [(t[0], round(t[1])) for t in r['tries']]); continue
    cm, cp, f, dk = chi(r); s = r['map50']['s']; word = w(cm, cp) if min(s) >= 100 else 'NO SCENE (gas lag)'
    print(lab, '%-11s chi2 %5.1f = mass %.1f + peaks %.1f | lag f %.2f %.2f, lens to galaxy %.0f %.0f, gas %.0f %.0f kpc | mass diff %+.2f %+.2f (1e9) | start %.0f (x%.2f) passage %.0f after %.0f at %.0f, %.3f Gyr | both ways %.1f, gas at 209/194 %.1f, peak error .125 %.1f' % (
        word, cm + cp, cm, cp, *f, *r['map50']['d'], *s, *dk, r['start'], r['vf'], r['passage'], r['rate'], r['sep'], r['since'], sum(chi(r, True)[:2]), sum(chi(r, fixed=True)[:2]), sum(chi(r, err=.125)[:2])))
