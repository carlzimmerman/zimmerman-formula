"""I1, second task, follow-up: the split by disc length. python3 -I i1_halves2.py dir"""
import sys; sys.path.insert(0,sys.argv[1]); from i1_halves import *
def go(d):
    s=make('A',d); g=prop(s); L=g['length']<np.median(g['length']); W=g['pull']<1.45; o=[]; f=lambda p:f"a0 {np.exp(p[0]):.2f} slope {p[1]:.2f} gas {10**p[2]:.2f} round {p[3]:.2f} heavy {1+p[4]:.2f} grad {p[5]:+.3f}"
    base=fit(s,'A',0.)[1]
    for nm,ms in (('length',[L,~L]),('length and pull 1.45',[L&W,L&~W,~L&W,~L&~W])):
        P=[take(s,np.where(m)[0]) for m in ms]; r=[fit(q,'A',0.) for q in P]; o.append(f"distances {d}, split by {nm} (median {np.median(g['length']):.2f} kpc): gain {base-sum(x[1] for x in r):.1f}; one a0: {base-shared(P,'A',0.)[1]:.1f}"); o+=[f"   n {q.ng} {f(x[0])}" for q,x in zip(P,r)]
        for l in 'AB':
            z=[fit(q,l) for q in P]; w=np.array([1/x[2]**2 for x in z]); a=np.array([x[0][7] for x in z]); o.append(f"   {l}: {a.round(2)} weighted {(a*w).sum()/w.sum():+.2f} +- {w.sum()**-.5:.2f} (curvature); one a0 and size {shared(P,l)[0][0][7]:+.2f}")
    return '\n'.join(o)
if __name__=='__main__':
    with Pool(2) as po: t='\n'.join(po.map(go,[0,1]))
    print(t); open('I1_halves.out','a').write('\nfollow-up: '+t+'\n')
