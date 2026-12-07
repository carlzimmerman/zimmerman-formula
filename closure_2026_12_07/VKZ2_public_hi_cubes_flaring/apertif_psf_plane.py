import sys, math, urllib.request, numpy as np
from scipy.optimize import curve_fit
U, k, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
nx, ny, hdr = 661, 1321, 8640
start = hdr + k * nx * ny * 4
req = urllib.request.Request(U, headers={'Range': f'bytes={start}-{start + nx*ny*4 - 1}'})
import os
raw = open(out,'rb').read() if os.path.exists(out) else urllib.request.urlopen(req, timeout=180).read()
open(out, 'wb').write(raw)
a = np.frombuffer(raw, dtype='>f4').reshape(ny, nx).astype(float)
cy, cx = 660, 660  # CRPIX 661 (1-based)
print('peak', a.max(), 'at', np.unravel_index(a.argmax(), a.shape), 'value at crpix', a[cy, cx])
L = a[cy-15:cy+16, cx-15:cx+1]               # columns dx = -15..0
R = a[cy-15:cy+16, cx-15:cx][::-1, ::-1]     # P(dx,dy) = P(-dx,-dy): columns dx = 1..15
s = np.hstack([L, R])
assert s.shape == (31, 31) and abs(s[15, 15] - 1) < 1e-6
yy, xx = np.mgrid[-15:16, -15:16]
def g(c, A, x0, y0, sa, sb, th):
    x, y = c
    ct, st = math.cos(th), math.sin(th)
    u = (x - x0) * ct + (y - y0) * st; v = -(x - x0) * st + (y - y0) * ct
    return (A * np.exp(-0.5 * (u / sa) ** 2 - 0.5 * (v / sb) ** 2)).ravel()
m = s > 0.3 * s.max()
X = np.vstack([xx[m], yy[m]])
p, _ = curve_fit(lambda c, *q: g(c, *q), X, s[m], p0=[1, 0, 0, 2, 4, 1.5])
pix = 6.0
f = 2 * math.sqrt(2 * math.log(2)) * pix
A, x0, y0, sa, sb, th = p
fa, fb = abs(sa) * f, abs(sb) * f
bmaj, bmin = max(fa, fb), min(fa, fb)
# angle of the major axis in pixel frame: th is the angle of 'u' axis from +x (west-east flipped: +x = west since CDELT1<0)
ang_u = th if fa >= fb else th + math.pi / 2
# sky PA (E of N): +y = north, +x = west -> east = -x
ex, ny_ = -math.cos(ang_u), math.sin(ang_u)
pa = math.degrees(math.atan2(ex, ny_)) % 180
print(f'main lobe FWHM {bmaj:.1f} x {bmin:.1f} arcsec, PA {pa:.1f} deg')
