"""GWP13B, no vote, after the voting runs were read: do my own two stream rules (PLAN, choice 2) make the clusters' misses? canonical; ln K/K_law at 50 .. 1000 kpc"""
import os, subprocess; os.nice(10)
import model as M; from model import *; from multiprocessing import Pool
S = open(os.path.join(HERE, 'meet.h')).read()
A = '||(st[i]==0&&st[j]==0))continue;\n      if(m[i]>m[j]){int c=i;i=j;j=c;}'; B = 'tc=.5*sqrt(t2>0?t2:0);st[i]=2;if(both)st[j]=2;\n      if(slow)'
assert S.count(A) == 1 and S.count(B) == 1
W = {'as voted': S, 'spreading shells meet too': S.replace(A, A.replace('||(st[i]==0&&st[j]==0)', '')), 'sideways 0.35 given after a meeting too': S.replace(B, 'tc=.5*sqrt(t2>0?t2:0);if(st[i])st[i]=2;if(both&&st[j])st[j]=2;\n      if(slow)')}
W['both: spreading shells meet, and get 0.35 at their first turn all the same'] = W['spreading shells meet too'].replace(B, 'tc=.5*sqrt(t2>0?t2:0);if(st[i])st[i]=2;if(both&&st[j])st[j]=2;\n      if(slow)')
def job(j):
    w, kind, e = j; M.lib = C.CDLL(os.path.join(EXT, 'rule%d.so' % list(W).index(w))); o = cluster(kind, 'canonical', e, k=200., wb=800.)
    return f'{w} | {kind} e {e}: ' + ' '.join(f'{q:.2f}' for q in np.log((o[0] / Klaw(o[1])).mean(0))) + f' | meetings soft {call.led[2]:.0f} breaking {call.led[3]:.0f} unequal {call.led[4]:.0f}'
if __name__ == '__main__':
    for i, w in enumerate(W):
        d = os.path.join(EXT, 'rule%d' % i); os.makedirs(d, exist_ok=True); open(d + '/meet.h', 'w').write(W[w]); open(d + '/shell.c', 'w').write(open(os.path.join(HERE, 'shell.c')).read())
        subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-shared', '-o', d + '.so', d + '/shell.c'])
    with Pool(5) as p, open(os.path.join(HERE, 'extra_rules.out'), 'w') as g:
        for s in p.imap(job, [(w, k, e) for w in W for e in (.25, .6) for k in KIND]): print(s, flush=True); g.write(s + '\n')
