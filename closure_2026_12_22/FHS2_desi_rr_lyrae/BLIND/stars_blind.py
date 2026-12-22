"""FHS2 blind repeat, part 1: read the star lists, turn them into Galactic positions and speeds, apply the frozen cuts.

Written from FROZEN_CRITERIA.md (FHS2), AMENDMENT_A1.md and FROZEN_CRITERIA.md (FHS1) alone, without the main run's program.
Axes: x from the Sun to the centre, y along the disc's rotation, z to the north. Speeds in km/s, distances in kpc, angles in degrees.
"""
import csv
import os
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
DAY = os.path.dirname(LANE)
ROOT = os.path.dirname(DAY)
EXT = os.path.join(ROOT, '_external_data')
FHS1 = os.path.join(DAY, 'FHS1_far_halo_star_speeds')
OCR = os.path.join(os.path.dirname(ROOT), 'ocr1_data_2026_12_02')

R0 = 8.122
ZSUN = 0.0208
VSUN = np.array([12.9, 245.6, 7.78])
KMAS = 4.74047
ARCSEC = np.pi / 180.0 / 3600.0

# ---------------------------------------------------------------- frame
# Rotation from equatorial (J2000 / ICRS) to Galactic axes, built from the defining angles (pole RA, Dec; longitude of the north celestial pole).
_RA_P, _DE_P, _L_CP = np.radians([192.8594812065348, 27.12825118085622, 122.9319185680026])


def _make_rotation():
    """rows = Galactic x, y, z axes written in equatorial components"""
    zg = np.array([np.cos(_DE_P) * np.cos(_RA_P), np.cos(_DE_P) * np.sin(_RA_P), np.sin(_DE_P)])
    ncp = np.array([0.0, 0.0, 1.0])
    # direction in the Galactic plane towards which the celestial pole projects has longitude _L_CP
    p = ncp - np.dot(ncp, zg) * zg
    p /= np.linalg.norm(p)
    q = np.cross(zg, p)
    xg = np.cos(_L_CP) * p - np.sin(_L_CP) * q
    yg = np.sin(_L_CP) * p + np.cos(_L_CP) * q
    return np.array([xg, yg, zg])


ROT = _make_rotation()


def dot(a, b):
    """a (n, k) times b (k,) or (k, m), without the machine's BLAS (which raises false warnings here)"""
    return np.einsum('...k,k->...', a, b) if np.ndim(b) == 1 else np.einsum('...k,km->...m', a, b)


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], axis=-1)


def local_axes(ra, dec):
    """unit vectors away from the Sun, to the east and to the north at each star, in Galactic axes; shape (n, 3, 3): [star, which, axis]"""
    a, d = np.radians(ra), np.radians(dec)
    n = unit(ra, dec)
    east = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], axis=-1)
    north = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], axis=-1)
    return np.stack([dot(n, ROT.T), dot(east, ROT.T), dot(north, ROT.T)], axis=1)


def gal_lb(ra, dec):
    g = dot(unit(ra, dec), ROT.T)
    return np.degrees(np.arctan2(g[..., 1], g[..., 0])) % 360.0, np.degrees(np.arcsin(np.clip(g[..., 2], -1, 1)))


def position(ra, dec, dist):
    """Galactic position with the Sun at (-R0, 0, ZSUN)"""
    g = dot(unit(ra, dec), ROT.T)
    return g * np.asarray(dist)[..., None] + np.array([-R0, 0.0, ZSUN])


def sgr_latitude(ra, dec):
    """latitude above the plane of the Sagittarius stream; coefficients of the published equatorial form (Belokurov et al. 2014, appendix)"""
    u = unit(ra, dec)
    return np.degrees(np.arcsin(np.clip(0.28103559 * u[..., 0] - 0.42223415 * u[..., 1] + 0.86182209 * u[..., 2], -1, 1)))


def sgr_longitude(ra, dec):
    u = unit(ra, dec)
    return np.degrees(np.arctan2(-0.93595354 * u[..., 0] - 0.31910658 * u[..., 1] + 0.14886895 * u[..., 2],
                                 0.21215555 * u[..., 0] - 0.84846291 * u[..., 1] - 0.48487186 * u[..., 2])) % 360.0


# ---------------------------------------------------------------- known satellites (FHS1 section 4)
CIRCLES = [('LMC', 80.89, -69.76, 15), ('SMC', 13.19, -72.83, 8), ('Fornax', 40.00, -34.45, 3), ('Sculptor', 15.04, -33.71, 3),
           ('Draco', 260.06, 57.92, 3), ('Ursa Minor', 227.29, 67.22, 3), ('Sextans', 153.26, -1.61, 3), ('Carina', 100.40, -50.97, 3),
           ('Leo I', 152.12, 12.31, 3), ('Leo II', 168.37, 22.15, 3), ('Bootes I', 210.03, 14.50, 3), ('Crater II', 177.31, -18.41, 3),
           ('NGC 2419', 114.54, 38.88, 1), ('Ursa Major I', 158.72, 51.92, 2), ('Pal 3', 151.38, 0.07, 1), ('Pal 4', 172.32, 28.97, 1),
           ('Pal 14', 242.75, 14.96, 1), ('Eridanus', 66.19, -21.19, 1), ('Hercules', 247.76, 12.79, 1), ('AM 1', 58.76, -49.62, 1)]


def in_circles(ra, dec):
    u = unit(np.asarray(ra, float), np.asarray(dec, float))
    bad = np.zeros(len(u), bool)
    for _, a, d, rad in CIRCLES:
        c = unit(np.array(a, float), np.array(d, float))
        bad |= dot(u, c) > np.cos(np.radians(rad))
    return bad


# ---------------------------------------------------------------- small readers
def read_vizier(path):
    """a tab separated table of the VizieR kind: '#' lines, blank line, names, units, dashes, rows"""
    with open(path, encoding='utf-8', errors='replace') as fh:
        rows = [ln.rstrip('\n') for ln in fh if not ln.startswith('#') and ln.strip()]
    names = rows[0].split('\t')
    start = next(i for i, ln in enumerate(rows) if set(ln.replace('\t', '').strip()) == {'-'}) + 1
    cols = list(zip(*[ln.split('\t')[:len(names)] for ln in rows[start:]]))
    return {k: list(c) for k, c in zip(names, cols)}


def num(col):
    out = np.full(len(col), np.nan)
    for i, s in enumerate(col):
        s = s.strip()
        if s:
            try:
                out[i] = float(s)
            except ValueError:
                pass
    return out


def read_csv(path, wanted=None):
    with open(path, newline='', encoding='utf-8') as fh:
        rd = csv.reader(fh)
        names = next(rd)
        rows = [r for r in rd if r]
    cols = {}
    for j, k in enumerate(names):
        if wanted is None or k in wanted:
            cols[k] = [r[j] for r in rows]
    return cols


def sphere_match(ra1, dec1, ra2, dec2, arcsec):
    """for each star of list 1 the nearest star of list 2 within the radius: index (or -1) and separation in arcsec"""
    if len(ra2) == 0 or len(ra1) == 0:
        return np.full(len(ra1), -1), np.full(len(ra1), np.inf)
    t = cKDTree(unit(np.asarray(ra2, float), np.asarray(dec2, float)))
    d, j = t.query(unit(np.asarray(ra1, float), np.asarray(dec1, float)), k=1)
    sep = 2 * np.arcsin(np.clip(d / 2, 0, 1)) / ARCSEC
    j = np.where(sep <= arcsec, j, -1)
    return j, sep


# ---------------------------------------------------------------- the reference tables
_cache = {}


def ps1():
    if 'ps1' not in _cache:
        t = read_vizier(os.path.join(EXT, 'ps1_rrlyrae_sesar2017_J_AJ_153_204', 'table5_subset.tsv'))
        _cache['ps1'] = dict(ra=num(t['RAJ2000']), dec=num(t['DEJ2000']), s3ab=num(t['S3ab']), s3c=num(t['S3c']), dm=num(t['DM']))
    return _cache['ps1']


def des():
    if 'des' not in _cache:
        t = read_vizier(os.path.join(EXT, 'des_y6_rrlyrae_stringer2021_J_ApJ_911_109', 'table1.tsv'))
        _cache['des'] = dict(ra=num(t['RAJ2000']), dec=num(t['DEJ2000']), rf3=num(t['RF3']), dm=num(t['mu']))
    return _cache['des']


def gaia_rrl():
    if 'rrl' not in _cache:
        t = read_csv(os.path.join(OCR, 'ocr1_rrl_dr4.csv'))
        o = {k: num(t[k]) for k in ('ra', 'dec', 'l', 'b', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe', 'g')}
        o['id'] = np.array([int(s) for s in t['source_id']], dtype=np.int64)
        o['cls'] = np.array(t['cls'])
        _cache['rrl'] = o
    return _cache['rrl']


def gaia_rows():
    """DR4 rows fetched at the positions of the radial-velocity stars, both lanes"""
    if 'rows' not in _cache:
        out = {k: [] for k in ('id', 'ra', 'dec', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe', 'g', 'bp_rp', 'plx', 'eplx')}
        ren = dict(phot_g_mean_mag='g', parallax='plx', parallax_error='eplx')
        for p in (os.path.join(FHS1, 'data', 'gaia_dr4_rv73.csv'), os.path.join(LANE, 'data', 'gaia_dr4_dr.csv')):
            t = read_csv(p)
            ids = [int(s) for s in t['source_id']]
            for i, sid in enumerate(ids):
                if sid in out['id']:
                    continue
                out['id'].append(sid)
                for k in t:
                    kk = ren.get(k, k)
                    if kk in out and kk != 'id':
                        s = t[k][i].strip()
                        out[kk].append(float(s) if s and s.lower() not in ('null', 'nan', '--') else np.nan)
        _cache['rows'] = {k: (np.array(v, dtype=np.int64) if k == 'id' else np.array(v, float)) for k, v in out.items()}
    return _cache['rows']


# ---------------------------------------------------------------- the lists: every one returns the same columns, no cut on radius or speed
COLS = ('ra', 'dec', 'dist', 'vgsr', 'ev')


def list_bhb():
    from astropy.io import fits
    with fits.open(os.path.join(EXT, 'desi_dr1_mws_bhb_v1.0', 'MWS_BHB.fits')) as h:
        rv, fm, ga = h['RVTAB'].data, h['FIBERMAP'].data, h['GAIA'].data
        ok = np.array(rv['PRIMARY'], bool)
        ra, dec = np.array(rv['TARGET_RA'], float), np.array(rv['TARGET_DEC'], float)
        v, ev = np.array(rv['VRAD'], float), np.array(rv['VRAD_ERR'], float)
        dist = np.array(fm['DIST'], float)
        sid = np.array(ga['SOURCE_ID'], dtype=np.int64)
    ok &= np.isfinite(v) & np.isfinite(ev) & np.isfinite(dist) & (dist > 0) & (ev > 0)
    ra, dec, v, ev, dist, sid = ra[ok], dec[ok], v[ok], ev[ok], dist[ok], sid[ok]
    ax = local_axes(ra, dec)
    return dict(ra=ra, dec=dec, dist=dist, vgsr=v + dot(ax[:, 0], VSUN), ev=ev, dr3=sid, ref=np.arange(len(ra)))


def list_kg():
    t = read_vizier(os.path.join(FHS1, 'data', 'kg_xue14_rgc40.tsv'))
    ra, dec, v, ev, dist = (num(t[k]) for k in ('RAJ2000', 'DEJ2000', 'HRV', 'e_HRV', 'Dist'))
    ax = local_axes(ra, dec)
    return dict(ra=ra, dec=dec, dist=dist, vgsr=v + dot(ax[:, 0], VSUN), ev=ev, ref=np.arange(len(ra)), feh=num(t['[Fe/H]']), prgb=num(t['pRGB']),
                edm=num(t['eDM']))


def confirmed_rr(ra, dec, arcsec=2.0):
    """in PS1's full RR Lyrae table (any score) or in Gaia DR4's RRab list"""
    j1, _ = sphere_match(ra, dec, ps1()['ra'], ps1()['dec'], arcsec)
    g = gaia_rrl()
    m = g['cls'] == 'RRab'
    j2, _ = sphere_match(ra, dec, g['ra'][m], g['dec'][m], arcsec)
    return (j1 >= 0) | (j2 >= 0)


def list_rl(shift=44.0, need_confirmed=True):
    t = read_vizier(os.path.join(FHS1, 'data', 'rl_cohen17.tsv'))
    keep = np.array([s.strip() != 'a' for s in t['Sgr']])
    ra, dec, v, ev, dist = (num(t[k])[keep] for k in ('RAJ2000', 'DEJ2000', 'RV-GSR', 'e_RV-GSR', 'Dist'))
    out = dict(ra=ra, dec=dec, dist=dist, vgsr=v + shift, ev=ev, ref=num(t['recno'])[keep].astype(int), qual=num(t['Qual'])[keep])
    if need_confirmed:
        ok = confirmed_rr(ra, dec)
        out = {k: x[ok] for k, x in out.items()}
    return out


def desi_rr_table():
    """DESI's RR Lyrae table with positions rebuilt from the l, b of its figure file"""
    if 'drt' not in _cache:
        d = os.path.join(EXT, 'desi_y1_rrl_zenodo_21231356', 'unzipped')
        want = ('source_id', 'FEH', 'system_name', 'in_gc_dwarf', 'v0_16', 'v0_50', 'v0_84', 'v0_std', 'dh', 'dh_err', 'SN', 'RVS_WARN')
        t = read_csv(os.path.join(d, 'DESI_DR1_RRLs.csv'), want)
        f = read_csv(os.path.join(d, 'fig2.csv'))
        lb = {int(s): (float(a), float(b)) for s, a, b in zip(f['source_id'], f['l'], f['b'])}
        ids = np.array([int(s) for s in t['source_id']], dtype=np.int64)
        l = np.array([lb.get(int(i), (np.nan, np.nan))[0] for i in ids])
        b = np.array([lb.get(int(i), (np.nan, np.nan))[1] for i in ids])
        lr, br = np.radians(l), np.radians(b)
        g = np.stack([np.cos(br) * np.cos(lr), np.cos(br) * np.sin(lr), np.sin(br)], axis=-1)
        e = dot(g, ROT)                                    # Galactic to equatorial
        o = dict(id=ids, l=l, b=b, ra=np.degrees(np.arctan2(e[:, 1], e[:, 0])) % 360, dec=np.degrees(np.arcsin(np.clip(e[:, 2], -1, 1))))
        o['name'] = np.array([s.strip()[2:-1] if s.strip().startswith("b'") else s.strip() for s in t['system_name']])
        for k in ('FEH', 'v0_16', 'v0_50', 'v0_84', 'v0_std', 'dh', 'dh_err', 'SN'):
            o[k] = num(t[k])
        _cache['drt'] = o
    return _cache['drt']


def desi_rr_modulus(t, paper=False):
    """rule 1 of FHS2: PS1's modulus where PS1 has the star with a sure score, otherwise DESI's own magnitude with one fixed absolute magnitude"""
    own = 5 * np.log10(100 * t['dh'])
    if paper:
        return own, np.zeros(len(own), bool), np.full(len(own), -1)
    dm = own + 0.33 * t['FEH'] + 1.05 - 0.485
    p = ps1()
    sure = np.where(p['s3ab'] > 0.9)[0]
    j, _ = sphere_match(t['ra'], t['dec'], p['ra'][sure], p['dec'][sure], 1.0)
    hit = j >= 0
    dm = np.where(hit, p['dm'][sure][np.maximum(j, 0)], dm)
    return dm, hit, np.where(hit, sure[np.maximum(j, 0)], -1)


def list_dr(paper_dist=False, field_only=True):
    t = desi_rr_table()
    dm, hit, _ = desi_rr_modulus(t, paper_dist)
    ev = 0.5 * (t['v0_84'] - t['v0_16'])
    ok = np.isfinite(t['ra']) & np.isfinite(dm) & np.isfinite(t['v0_50']) & np.isfinite(ev) & (ev > 0)
    if field_only:
        ok &= t['name'] == ''
    p = ps1()
    j, _ = sphere_match(t['ra'], t['dec'], p['ra'], p['dec'], 1.0)
    sc = np.where(j >= 0, np.fmax(p['s3ab'][np.maximum(j, 0)], p['s3c'][np.maximum(j, 0)]), 0.0)
    ax = local_axes(t['ra'], t['dec'])
    o = dict(ra=t['ra'], dec=t['dec'], dist=10 ** (dm / 5 - 2), vgsr=t['v0_50'] + dot(ax[:, 0], VSUN), ev=ev, ref=np.arange(len(dm)), dr3=t['id'],
             ps1dist=hit, score=sc, vstd=t['v0_std'], feh=t['FEH'])
    return {k: x[ok] for k, x in o.items()}


def list_pm(bmin=20.0):
    """Gaia DR4 RRab confirmed by PS1 (or, failing that, by the Dark Energy Survey), whose distance modulus is used"""
    g = gaia_rrl()
    ok = (g['cls'] == 'RRab') & (np.abs(g['b']) > bmin) & (g['ruwe'] < 1.4)
    for k in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr'):
        ok &= np.isfinite(g[k])
    i = np.where(ok)[0]
    p, s = ps1(), des()
    a = np.where(p['s3ab'] > 0.9)[0]
    c = np.where(s['rf3'] > 0.9)[0]
    j, _ = sphere_match(g['ra'][i], g['dec'][i], p['ra'][a], p['dec'][a], 1.0)
    k, _ = sphere_match(g['ra'][i], g['dec'][i], s['ra'][c], s['dec'][c], 1.0)
    dm = np.where(j >= 0, p['dm'][a][np.maximum(j, 0)], np.where(k >= 0, s['dm'][c][np.maximum(k, 0)], np.nan))
    src = np.where(j >= 0, 1, np.where(k >= 0, 2, 0))
    m = (src > 0) & np.isfinite(dm)
    i, dm, src = i[m], dm[m], src[m]
    o = {q: g[q][i] for q in ('id', 'ra', 'dec', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe', 'g')}
    o.update(dist=10 ** (dm / 5 - 2), dm=dm, src=src)
    return o


# ---------------------------------------------------------------- cuts
def sky_ok(ra, dec, band=15.0):
    return (np.abs(sgr_latitude(ra, dec)) >= band) & ~in_circles(ra, dec)


def add_place(o):
    """radius, l, b and the three local axes"""
    x = position(o['ra'], o['dec'], o['dist'])
    o['r'] = np.sqrt((x ** 2).sum(1))
    o['l'], o['b'] = gal_lb(o['ra'], o['dec'])
    return o


def attach_gaia(o, radius_deg=0.0005):
    """DR4 motion of the nearest gaia_source row within 0.0005 deg; ruwe < 1.4 and all pieces finite, otherwise none"""
    g = gaia_rows()
    j, sep = sphere_match(o['ra'], o['dec'], g['ra'], g['dec'], radius_deg * 3600)
    t = cKDTree(unit(g['ra'], g['dec']))
    near = t.query_ball_point(unit(o['ra'], o['dec']), 2 * np.sin(np.radians(radius_deg) / 2)) if len(o['ra']) else []
    o['nrow'] = np.array([len(q) for q in near], int)
    good = j >= 0
    jj = np.maximum(j, 0)
    for k in ('ruwe', 'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr'):
        o[k] = np.where(good, g[k][jj], np.nan)
        good &= np.isfinite(o[k])
    o['g'] = np.where(j >= 0, g['g'][jj], np.nan)
    o['plx'] = np.where(j >= 0, g['plx'][jj], np.nan)
    o['eplx'] = np.where(j >= 0, g['eplx'][jj], np.nan)
    o['gid'] = np.where(j >= 0, g['id'][jj], 0)
    o['sep'] = np.where(j >= 0, sep, np.nan)
    good &= o['ruwe'] < 1.4
    o['haspm'] = good
    return o


def side_speed(o):
    """sideways speed in the Galactic frame at the listed distance, and its error along its own direction (proper-motion errors as printed)"""
    ax = local_axes(o['ra'], o['dec'])
    k = KMAS * o['dist']
    ve = k * o['pmra'] + dot(ax[:, 1], VSUN)
    vn = k * o['pmdec'] + dot(ax[:, 2], VSUN)
    sp = np.hypot(ve, vn)
    a, b = ve / sp, vn / sp
    var = k ** 2 * ((a * o['pmra_error']) ** 2 + (b * o['pmdec_error']) ** 2 + 2 * a * b * o['pmra_pmdec_corr'] * o['pmra_error'] * o['pmdec_error'])
    return sp, np.sqrt(var)


def cut(o, m):
    return {k: (x[m] if isinstance(x, np.ndarray) and len(x) == len(m) else x) for k, x in o.items()}
