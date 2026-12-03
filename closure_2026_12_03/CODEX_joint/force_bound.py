"""Bound every finite-width field on the saved positive-mass snapshots."""
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

here = Path(__file__).resolve().parent
G = Q('4.30091e-6')
a0 = {f: Q(v)*Q('3.0857e13') for f,v in
      [('canonical','9.3603e-11'),('alt','1.1312e-10')]}


def bracket(row,scale):
    r = Q(row['kpc'])
    b = G*row['baryons']/r**2
    n = b+G*row['cold']/r**2
    v2 = (2*1430*r/(3*250**3))**2 * G*50000000000
    # g = n +/- sqrt(v2*A), g*(g-b)=b*A, A=2*scale*kappa.
    # In the variable sqrt(A) each boundary has one positive root.
    assert b > v2 and n>b
    def root(sign):
        l = sign*float(2*n-b)*math.sqrt(v2)
        y = (l+math.sqrt(l*l+4*float((b-v2)*n*(n-b))))/(2*float(b-v2))
        return y*y/(2*float(scale))
    lo, hi = root(-1),root(1)
    A = 2*scale*Q(2,5)
    # Certify a common separator using rational inequalities on the
    # serialized decimal masses. No numerical square-root comparison.
    w = n*(n-b)-(b-v2)*A
    assert w*w > (2*n-b)**2*v2*A
    assert (w>0 and lo>.4) if r==10 else (w<0 and hi<.4)
    required = (float(b)/2+math.sqrt(b*b/4+b*scale)-float(n))/math.sqrt(scale*v2)
    return dict(kpc=float(r),lo=lo,hi=hi,needed_over_max=required)


def main():
    out = []
    for name in ['width_run','history_run']:
        for row in json.loads((here/name/'collapse.json').read_text(),parse_float=Q):
            if row.get('response')=='off': continue
            pair = [bracket(row['readings'][i],a0[row['foot']]) for i in (0,2)]
            assert [v['kpc'] for v in pair]==[10,30]
            out.append(dict(source=name,foot=row['foot'],grid=row['grid'],
                            delay=row.get('tau_Gyr',0),pair=pair))
    assert len(out)==22
    print('Minimum 10 kpc lower bound',min(v['pair'][0]['lo'] for v in out))
    print('Maximum 30 kpc upper bound',max(v['pair'][1]['hi'] for v in out))
    Path(sys.argv[1]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
