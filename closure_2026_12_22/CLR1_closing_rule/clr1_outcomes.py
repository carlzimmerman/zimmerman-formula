"""CLR1_closing_rule: every way the closing word can still come out, given the words that are in. Information only; adopts nothing.
usage: python3 -B clr1_outcomes.py words.json [CXC2 word]
Three lines per case: the rule fixed beforehand; later tests voting (OFC2, CXC1); and, if CXC2's word is given, CXC2 in CXC1's place (a line no amendment foresees).
KWH1 is taken as it stands in words.json."""
import json, sys, subprocess, tempfile, os
H = os.path.dirname(os.path.abspath(__file__)); W = json.load(open(sys.argv[1])); X = sys.argv[2] if len(sys.argv) > 2 else None
def run(w):
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as t: json.dump(w, t)
    o = subprocess.run([sys.executable, '-B', os.path.join(H, 'clr1_rule.py'), 'close', t.name], capture_output=True, text=True).stdout; os.unlink(t.name)
    one = [l.split(': ', 1)[1] for l in o.splitlines() if l.startswith('== ')]; two = [l.split('decision): ', 1)[1].split('   A ')[0] for l in o.splitlines() if 'allowed to vote' in l]
    return ' / '.join(sorted(set(one))), ' / '.join(sorted(set(two)))
for h in sorted(set(W[f]['KWH1'] for f in W)):
    print('KWH1 (both programs in, abc7fff418): %s' % h)
    for k in ('NOT IN', 'FLOOR STANDS', 'UNSAFE', 'NOT EVALUABLE', 'FLOOR LOWERED', 'FLOOR GONE'):
        w = {f: dict(W[f], KTP1=k, KWH1=h) for f in W}; a, b = run(w); line = '   KTP1 %-14s rule: %-32s later tests voting: %-48s' % (k, a, b)
        if X: line += ' CXC2 in CXC1\'s place: %s' % run({f: dict(w[f], CXC1=X) for f in w})[1]
        print(line)
