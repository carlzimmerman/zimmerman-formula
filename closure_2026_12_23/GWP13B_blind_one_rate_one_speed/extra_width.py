"""GWP13B, no vote, after the voting runs: 'spreading shells meet too' with narrower places, canonical, X-COP-like, history 0.25. If that rule's effect is real it stays; if it is only the width of a place it goes away. Free share of all matter by age"""
from extra_rules import *
def job2(j):
    w, wid = j; M.lib = C.CDLL(os.path.join(EXT, 'rule%d.so' % list(W).index(w))); T = np.array([.12, .2, .5, 1, 2, 4, age(.06)]); m = None
    o = cluster('XCOP', 'canonical', .25, k=200., wb=800., wid=wid, full=True); r = np.log((o[0] / Klaw(o[1])).mean(0)); h = []
    q = cluster('XCOP', 'canonical', .25, k=200., wb=800., wid=wid, ts=T, R=np.array([1e6])); e = call.eng
    return f'{w} | places {wid}: ' + ' '.join(f'{x:.2f}' for x in r) + ' | free share of all matter at ' + ' '.join(f'{t:.1f}:{1 - x:.3f}' for t, x in zip(T, e[:, 6])) + ' Gyr'
if __name__ == '__main__':
    with Pool(5) as p, open(os.path.join(HERE, 'extra_width.out'), 'w') as g:
        for s in p.imap(job2, [(w, x) for w in list(W)[1:2] for x in (.05, .025, .0125, .00625)] + [('as voted', x) for x in (.05, .0125)]): print(s, flush=True); g.write(s + '\n')
