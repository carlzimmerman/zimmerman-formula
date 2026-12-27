"""GRH3, after the vote and after the blind program was read. The page says "loose charge touches everything"; the program that voted skips a touch of two bits that both still spread with the universe and never turned (both0=0 in GWP14B's meet.h).
Here the same programs, main setting, with both0=1: the page read to the letter. Galaxies without a merger, under both laws: GRH3 (w_b 900, _external_data/grh3) and GRH5 (w_b 750, healing, _external_data/grh5v).
  python3 -B grh3_literal.py PROCS run|grade . Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, re, sys, subprocess; from multiprocessing import Pool
import grh3_run as R
EX = os.path.join(R.HERE, '..', '..', '_external_data'); OUT = EX + '/grh3/literal'; os.makedirs(OUT, exist_ok=True)
PRG = dict(GRH3=('grh3', '900'), GRH5=('grh5v', '750')); MS = ('1e9', '1e10', '6.6e10', '1e11', '3e11')
J = [(p, f, m, i, b) for i in (0, 9, 3, 6, 10, 1, 2, 4, 5, 7, 8, 11) for m in MS for p in PRG for f in R.A0 for b in (1, 0)]
J = [j for j in J if j[4] or (j[0], j[3]) in (('GRH3', 0), ('GRH3', 9))]  # both0=0: a check that the stored vote comes back
def path(j): return OUT + '/' + '_'.join(map(str, j)) + '.txt'
def one(j):
    if os.path.exists(path(j)): return j
    p, f, m, i, b = j; d, wb = PRG[p]
    o = subprocess.run(['nice', '-n', '10', f'{EX}/{d}/gal', 'mb=' + m, 'n=%d' % R.NS[m], 'a0=' + R.A0[f], 'kin=1', 'k=500', 'q=.15', 'wb=' + wb, 'both0=%d' % b] + R.H[i].split(), capture_output=True, text=True).stdout
    if 'RUN' in o: open(path(j) + '.t', 'w').write(o); os.replace(path(j) + '.t', path(j))
    return j
def rd(p): s = open(p).read(); return {k: float(re.search(rf' {k}=(\S+)', s)[1]) for k in ('OK', 'worst', 'at')}
if __name__ == '__main__':
    if sys.argv[2] == 'run':
        with Pool(int(sys.argv[1])) as P:
            for n, j in enumerate(P.imap_unordered(one, [j for j in J if not os.path.exists(path(j))], 1)): print(n + 1, j, os.path.exists(path(j)), flush=True)
        print('done')
    else:
        L = []; S = [j for j in J if j[4] == 0]; same = sum(open(path(j)).read().strip() == open(R.path(('g', j[1], j[2], j[3], 'main'))).read().strip() for j in S)
        L.append(f'check: with both0=0, {same} of {len(S)} runs give the stored vote back, every printed character')
        for p in PRG:
            for f in R.A0:
                for m in MS:
                    q = [rd(path((p, f, m, i, 1))) for i in range(12)]; n = sum(x['OK'] == 1 for x in q); a = sum(x['OK'] == 1 for x in q[:6])
                    L.append(f"{p} {f} {m} Msun, read to the letter: on the law {n} of 12, {a} of histories 0 to 5: {'holds' if n >= 10 and a >= 5 else 'DOES NOT HOLD'}; worst by history " + ' '.join('%+.3f' % x['worst'] for x in q))
        L.append('GRH3; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); print('\n'.join(L)); open(R.HERE + '/grh3_literal.out', 'w').write('\n'.join(L) + '\n')
