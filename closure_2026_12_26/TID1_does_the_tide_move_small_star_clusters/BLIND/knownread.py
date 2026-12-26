"""what the fit gives on the made-up skies"""
from core import *
cl, st, _ = places(); a = loadask(cl, 'all'); m = cl.main.values; cm = cl[m].reset_index(drop=True)
A, H = a[0][m], a[1][m]; f = cosang(cm)
print('asked stream, l slope: mean %.2f, spread %.2f; b slope: mean %.2f, spread %.2f (km/s/kpc)' % (A[:, 0].mean(), A[:, 0].std(), A[:, 3].mean(), A[:, 3].std()))
print('asked stretch, spread l %.2f b %.2f' % (H[:, 0].std(), H[:, 3].std()))
for fn in sorted(glob.glob(EXT+'/sky_*.npz')):
    z = np.load(fn); Y, C = z['Y'], z['C']
    c, V, w, t = FH(Y, C, A, H); r = boot(lambda i: FH(Y[i], C[i], A[i], H[i], tau=t)[0], len(Y), 100)
    p, Vp, _, tp = PQ(Y, C, H, f); q = PQ(A+H, C, H, f, tau=tp)[0]
    b = boot(lambda i: PQ(Y[i], C[i], H[i], f[i], tau=tp)[0], len(Y), 100)
    an = ang(p[2], p[3]); ea = np.degrees(np.hypot(p[2]*b[:, 3].std(), p[3]*b[:, 2].std())/(p[2]**2+p[3]**2)/2)
    print('%-8s F %+.2f +- %.2f  H %+.2f +- %.2f  growth %+.2f +- %.2f | P %+.1f +- %.1f Q %+.1f +- %.1f axis %+.0f +- %.0f, asked P %.1f Q %.1f axis %+.0f | own scatter %.1f %.1f' % (
        os.path.basename(fn)[4:-4], c[0], r[:, 0].std(), c[1], r[:, 1].std(), c[2], r[:, 2].std(), p[2], b[:, 2].std(), p[3], b[:, 3].std(), an, ea, q[2], q[3], ang(q[2], q[3]), *np.sqrt(t)), flush=True)
