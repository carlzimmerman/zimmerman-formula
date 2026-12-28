"""Program two for LINE_SMOOTH.md: ../second_weigh.py with galaxies of measured size (../real/second_real.py), M the mass inside, push from the energy: extra pull inward r^2 u/(G m). python3 -W ignore second_smooth.py <row> [<footing>]
-> _external_data/one_pull_settled_weigh/two_smooth_<row>.npz, laid out as ../real/second_real.py lays them out"""
import pathlib, sys
MY = sys.argv[1:]; p_ = pathlib.Path(__file__).resolve().parent.parent / 'real' / 'second_real.py'; t_ = p_.read_text(); FILE_ = __file__; __file__ = str(p_); sys.argv = ['x', *MY]
def R_(a, b, n=1):
    global t_
    assert t_.count(a) == n, (t_.count(a), a); t_ = t_.replace(a, b)
R_("BASE.update(", "BASE.update(mix=1, lo=12.32, hi=12.72, "); R_("tag = f'real_{n}'", "tag = f'smooth_{n}'")
R_("_weighed = weighed\n", '''_weighed = weighed; _Weigher = Weigher
REAL = dict(main={}, draw1=dict(seed=1), draw2=dict(seed=2), nopush=dict(push=0), wall=dict(mix=0), lower=dict(lo=12.12, hi=12.52), higher=dict(lo=12.52, hi=12.92), half=dict(lo=12.42, hi=12.62), fine=dict(nr=260), grain=dict(seed=0, nd=6000))
class Weigher(_Weigher):
    """no smoothing, no slope: the reading is the mass inside itself"""
    def read(s, m): s.a = 0 * m; return np.log(m)
    mix = 1
    def energy(s, h, A, gc): return h * (A * gc - s.a0 * A + s.a0**2 * np.log1p(A / s.a0)) if s.mix else _Weigher.energy(s, h, A, gc)
    def push(s, m, q, A, gc):
        if not s.on: return 0 * s.r
        S = s.switch(m); A = np.abs(A); e = 1e-5; h = q * S; return -(s.energy(h + e, A, gc) - s.energy(h - e, A, gc)) / (2 * e) * q * s.ds * s.r**2 / (g_ * m)
''')
R_("def one(j):\n", '''_with_galaxies = weighed
def weighed(k):
    """the two actions mixed: h = q s parts of the law's, 1 - h of ordinary gravity's"""
    s = _with_galaxies(k)
    if not k['mix']: return s.replace('WG = Weigher(', 'Weigher.mix = 0; WG = Weigher(')
    def R(a, b, n=1):
        nonlocal s
        assert s.count(a) == n, (s.count(a), a); s = s.replace(a, b)
    R('np.minimum(1, 2 * q2 * sw)', '(q2 * sw)', 2); R('np.maximum(2 * q2 * sw - 1, 1e-4)', 'np.maximum(q2 * sw, 1e-4)'); R('np.minimum(1, 2 * sw)', 'sw', 2)
    R('aq * A_ / (aq + np.abs(A_))', 'aq * A_ / (a0 + np.abs(A_))'); R('c = aq / (aq + np.abs(A_)); d = step(np.maximum(c * c, 1e-9))', 'c = aq / (a0 + np.abs(A_)); d = step(np.maximum(c * a0 / (a0 + np.abs(A_)), 1e-9))')
    return s.replace('WG = Weigher(', 'Weigher.mix = 1; WG = Weigher(')
def one(j):
''')
R_("if __name__ == '__main__':", "__file__ = FILE_      # the workers load the file named here: it must be this one\nif __name__ == '__main__':")
R_("exec(compile(weighed(k),", "src = weighed(k); assert k['mix'] == 0 or 'Weigher.mix = 1' in src; exec(compile(src,")
exec(compile(t_, str(p_), 'exec')); __file__ = FILE_
