"""WFI2 addendum A4, second program, part 3 h7: the two or three soft spots pushed together (blue star masses too high, the shape of the
floor, eaten companions). Uses only worlds already computed. Run: nice -n 10 python3 a4_combos.py"""
from a4_attack import *


def main():
    P = Tee(os.path.join(HERE, 'a4_combos.out'))
    J = {}
    R_ = worlds()
    P('BLUE STAR MASSES TOO HIGH by the amount given')
    S = {}
    for s in (0., -.05, -.1, -.15, -.2):
        S[s] = sky18(True, blue_shift=s)
        LN = Lines(R_, S[s]['r'])
        show(P, 'blue %+.2f' % s, judge_all(S[s]['x'], S[s]['r'], S[s]['cov'], LN), 18, J)
        m = mass_need(S[s]['x'], S[s]['r'], S[s]['cov'], LN, A0F)
        P('       mass factor of blue halos, a 0: %.2f (%.2f to %.2f) chi2 %.1f; largest with a chance of 5 / 1 per cent %.2f / %.2f' % (*m[:4], *m[5]))
        P('       speeds ' + fmt(S[s]['x'][:9], 2) + ' | places ' + fmt(S[s]['x'][9:], 2) + ' | ln company ratio ' + fmt(S[s]['r'], 2))
    P('\nBLUE STAR MASSES 0.1 dex TOO HIGH, and')
    x = S[-.1]
    show(P, 'pairs not weighted', (lambda s: judge_all(s['x'], s['r'], s['cov'], Lines(R_, s['r'])))(sky18(False, blue_shift=-.1)), 18, J)
    show(P, 'satellites follow the link', judge_all(x['x'], x['r'], x['cov'], Lines(worlds(sat='link'), x['r'])), 18, J)
    show(P, 'hosts that are centrals only', judge_all(x['x'], x['r'], x['cov'], Lines(worlds(cen=True), x['r'])), 18, J)
    show(P, 'companions 0.3 above the cut', (lambda s: judge_all(s['x'], s['r'], s['cov'], Lines(worlds(ccut=.3, boots=False), s['r'])))(sky18(True, blue_shift=-.1, ccut=.3)), 18, J)
    show(P, 'floor shaped as the ring', (lambda s: judge_all(s['x'], s['r'], s['cov'], Lines(worlds(tmpl=True, boots=False), s['r'])))(sky18(True, blue_shift=-.1, tmpl=True)), 18, J)
    show(P, 'floor from fast pairs', (lambda s: judge_all(s['x'], s['r'], s['cov'], Lines(worlds(floor='vel', boots=False), s['r'])))(sky18(True, blue_shift=-.1, floor='vel')), 18, J)
    show(P, 'places inside 200 kpc', (lambda s: judge_all(s['x'], s['r'], s['cov'], Lines(R_, s['r'], rin=2)))(sky18(True, blue_shift=-.1, rin=2)), 18, J)
    for i, d in enumerate(EAT[1:5], 1):
        show(P, 'share %.1f eaten near red hosts' % d, judge_all(x['x'], x['r'], x['cov'], Lines(R_, x['r'], d=i)), 18, J)
    for e in (.15, .3):
        show(P, 'extra %.2f company of blue at equal halo mass' % e, judge_all(x['x'], x['r'], x['cov'], Lines(R_, x['r'], extra=e)), 18, J)
    P('\nFLOOR SHAPED AS THE RING, blue star masses as given, and')
    s = sky18(True, tmpl=True)
    W_ = worlds(tmpl=True, boots=False)
    for i, d in enumerate(EAT[1:4], 1):
        show(P, 'share %.1f eaten near red hosts' % d, judge_all(s['x'], s['r'], s['cov'], Lines(W_, s['r'], d=i)), 18, J)
    m = mass_need(s['x'], s['r'], s['cov'], Lines(W_, s['r']), A0F)
    P('       mass factor of blue halos, a 0: %.2f (%.2f to %.2f) chi2 %.1f; largest with a chance of 5 / 1 per cent %.2f / %.2f' % (*m[:4], *m[5]))
    json.dump({k: str(v) for k, v in J.items()}, open(os.path.join(HERE, 'a4_combos.json'), 'w'), indent=1)
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


if __name__ == '__main__':
    main()
