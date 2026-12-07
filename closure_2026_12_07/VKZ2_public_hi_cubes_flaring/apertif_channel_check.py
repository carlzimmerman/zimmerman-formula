import sys, math, os, urllib.request, numpy as np
U = sys.argv[1]; nx = ny = 661; hdr = 8640
ra0, de0, cr = 27.386631, 32.512899, 330  # 0-based crpix
ra, de = 27.382125, 32.5878333            # UGC 1281 (SPARC position)
dx = -(ra - ra0) * math.cos(math.radians(de0)) / 1.6666667e-3
dy = (de - de0) / 1.6666667e-3
gx, gy = int(round(cr + dx)), int(round(cr + dy))
print('galaxy pixel', gx, gy)
for k in [int(a) for a in sys.argv[2].split(',')]:
    out = f'psf/cube_ch{k}.raw'
    if not os.path.exists(out):
        s = hdr + k * nx * ny * 4
        r = urllib.request.Request(U, headers={'Range': f'bytes={s}-{s + nx*ny*4 - 1}'})
        open(out, 'wb').write(urllib.request.urlopen(r, timeout=180).read())
    a = np.frombuffer(open(out, 'rb').read(), dtype='>f4').reshape(ny, nx).astype(float)
    a[~np.isfinite(a)] = np.nan
    box = a[gy-25:gy+26, gx-25:gx+26]
    off = a[gy-25+150:gy+26+150, gx-25:gx+26]
    rms = np.nanstd(off)
    f = 1414448242.1875 + k * 12207.03125
    v = 299792.458 * (1420405751.77 / f - 1)
    print(f'ch {k} f {f/1e6:.4f} MHz v_topo {v:7.1f} km/s  box max {np.nanmax(box)*1e3:6.2f} mJy/b  off rms {rms*1e3:5.2f}  S/N {np.nanmax(box)/rms:5.1f}')
