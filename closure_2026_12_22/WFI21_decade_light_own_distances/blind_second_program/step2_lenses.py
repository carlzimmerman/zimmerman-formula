"""Lone lenses."""
from common import *
from scipy.spatial import cKDTree
d = fits.getdata(os.environ['WFI7_CAT'], 1)
ra, dec, z, m, red, fl, mag = [np.array(d[c]).astype(float) for c in
                               ('RA', 'DEC', 'Z', 'LOGMSTAR', 'QUIESCENT', 'Z_ASSIGNED_FLAG', 'APP_MAG_R')]
meas = (fl == 0) | (fl == -1); c = np.load(BIG+'cells.npz')
row = np.floor((dec+90)*10).astype(int); col = np.floor(ra*10).astype(int) % 3600
cls = np.digitize(m, CL)-1; ok = (cls >= 0) & (cls < 3) & meas
ok[ok] &= (z[ok] >= ZMIN) & (z[ok] < ZMAX[cls[ok]]); ok &= c['U'][row, col]
i = np.flatnonzero(ok); print('candidates', len(i))
r, e = np.radians(ra), np.radians(dec); X = np.stack([np.cos(e)*np.cos(r), np.cos(e)*np.sin(r), np.sin(e)], 1)
def ch(th): return 2*np.sin(np.radians(th)/2)
tr = cKDTree(X); keep = np.ones(len(i), bool)
for s in range(0, len(i), 5000):
    p = i[s:s+5000]; nb = tr.query_ball_point(X[p], ch(.25), workers=6)
    L = np.array([len(x) for x in nb]); a = np.repeat(np.arange(len(p)), L); j = np.concatenate(nb).astype(int)
    g = j != p[a]; a, j = a[g], j[g]
    x = ((ra[j]-ra[p[a]]+180) % 360-180)*np.cos(np.radians(dec[p[a]])); y = dec[j]-dec[p[a]]
    o = (np.floor(np.degrees(np.arctan2(y, x))/45).astype(int)) % 8
    h = np.zeros((len(p), 8), bool); h[a, o] = True; keep[s:s+5000] = h.all(1)
i = i[keep]; print('eight directions', len(i))
mi = np.flatnonzero(meas); tm = cKDTree(X[mi]); ui = np.flatnonzero(~meas); tu = cKDTree(X[ui]); lone = np.ones(len(i), bool)
for s in range(0, len(i), 5000):
    p = i[s:s+5000]; k = kpcdeg(z[p])
    for t, idx, R in ((tm, mi, 1000.), (tu, ui, 300.)):
        nb = t.query_ball_point(X[p], ch(R/k), workers=6); L = np.array([len(x) for x in nb]); a = np.repeat(np.arange(len(p)), L)
        j = idx[np.concatenate(nb).astype(int)]; q = p[a]
        if R == 1000.: bad = (j != q) & (m[j] > m[q]-.15) & (CK*np.abs(z[j]-z[q])/(1+z[q]) < 1500)
        else: bad = mag[j] < mag[q]
        lone[s+np.unique(a[bad])] = False
i = i[lone]; new = ~c['U0'][row[i], col[i]]
rr = (ra[i]-95) % 360; q = np.quantile(rr, np.linspace(0, 1, 21)); strip = np.clip(np.searchsorted(q, rr, side='right')-1, 0, 19)
np.savez(BIG+'lenses.npz', ra=ra[i], dec=dec[i], z=z[i], m=m[i], red=red[i] > 0, cls=cls[i], new=new, strip=strip, edges=q, south=south(ra[i]))
print('lone', len(i), 'south', south(ra[i]).sum())
for n, s in (('whole', new | True), ('new', new), ('old', ~new)):
    print(n, 'class: all, blue', [(int(((cls[i] == k) & s).sum()), int(((cls[i] == k) & s & (red[i] == 0)).sum())) for k in range(3)])
