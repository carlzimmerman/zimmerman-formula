"""BHS1 A9 copy audit: every line where BHS1/H/{Covariant,Variations,Stationary}.lean differs from its A5-A7
original BHS1/{...}.lean, after the declared renames (module BHS1. -> BHS1.H., namespaces BHS1.A5/A6/A7 ->
BHS1H.A5/A6/A7). Expected changes: the US docstring and definition, the openness proof (Ioo -> Iio), and the two
lemmas that read f < 1 from the membership (hr.2.2 -> hr.2). Anything else is reported as UNEXPECTED.
Also lists every line of the A5-A7 originals that mentions the 0 < f conjunct."""
import difflib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
LEAN = os.path.join(HERE, '..', '..', 'fable_independent_2026', 'lean_2026')
EXPECTED = [
    r'^/-- (BHS1 A9: )?radii with r > 0 and',
    r'^are inside; A5-A8 used 0 < f < 1\)\. -/$',
    r'^def US \(M Lam : ℝ\) : Set ℝ := \{r \| 0 < r ∧ (0 < fS M Lam r ∧ )?fS M Lam r < 1\}$',
    r'^  have := hc\.isOpen_inter_preimage isOpen_Ioi \((isOpen_Ioo \(a := \(0:ℝ\)\) \(b := 1\)|isOpen_Iio \(a := \(1:ℝ\)\))\)$',
    r'^  simp only \[US, Set\.mem_setOf_eq, Set\.mem_inter_iff, Set\.mem_Ioi, Set\.mem_preimage, Set\.mem_I(oo|io)\]$',
    r'^  have := hr\.2(\.2)?; rw \[fS_eq\] at this; linarith$',
    r'^  have h := hr\.2(\.2)?; unfold fS at h; unfold wS; linarith$',
]


def norm(line):
    line = line.replace('import BHS1.H.', 'import BHS1.')
    return re.sub(r'BHS1H\.A([567])', r'BHS1.A\1', line)


rep = {'files': {}, 'unexpected': [], 'zero_lt_f_lines': []}
for f in ['Covariant', 'Variations', 'Stationary']:
    a = open(os.path.join(LEAN, 'BHS1', f + '.lean')).read().splitlines()
    b = [norm(x) for x in open(os.path.join(LEAN, 'BHS1', 'H', f + '.lean')).read().splitlines()]
    changed = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if tag == 'equal':
            continue
        for k in range(i1, i2):
            changed.append(('-', k + 1, a[k]))
        for k in range(j1, j2):
            changed.append(('+', k + 1, b[k]))
    for sign, n, txt in changed:
        exp = any(re.search(p, txt) for p in EXPECTED)
        print('%s %-10s %s%-5d %s%s' % ('  ' if exp else '!!', f, sign, n, txt, '' if exp else '   <-- UNEXPECTED'))
        if not exp:
            rep['unexpected'].append([f, sign, n, txt])
    rep['files'][f] = {'lines_orig': len(a), 'lines_copy': len(b), 'changed': len(changed)}
    for k, txt in enumerate(a):
        if re.search(r'0 < fS|0 < f\b|\.2\.1.*US|US.*\.2\.1', txt):
            rep['zero_lt_f_lines'].append([f, k + 1, txt.strip()])
print('files:', rep['files'])
print('lines of A5-A7 mentioning 0 < f:', rep['zero_lt_f_lines'])
print('UNEXPECTED changes:', len(rep['unexpected']))
json.dump(rep, open(os.path.join(HERE, 'bhs1_a9_diff.json'), 'w'), indent=1)
sys.exit(1 if rep['unexpected'] else 0)
