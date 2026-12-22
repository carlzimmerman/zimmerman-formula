"""FSK1 blind second program. Written from FROZEN_CRITERIA.md and the catalogues only.
Stages, in order: prep, old, controls, fresh.  Usage: python3 fsk1_blind.py STAGE
Information only. kappa = 1/2, 5.41 and L* are fitted. Footings are never pooled."""
import sys, os, json, ctypes, subprocess, hashlib
import numpy as np
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from scipy.spatial import cKDTree
from scipy.stats import chi2, rankdata

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
EXT = REPO / '_external_data'
TMP = Path('/private/tmp/claude-501/s/537460714771/scratchpad/fsk1b')
OUT, JS = HERE / 'fsk1_blind.out', HERE / 'fsk1_blind.json'
G, C, MSUN, PC = 6.6743e-11, 2.99792458e8, 1.98847e30, 3.0856775814913673e16
KPC = 1e3 * PC
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
RINGS = np.array([60., 100., 160., 250.])
NTH = 4
DECMIN = -5.0
RA0, DEC0 = 128.0, -5.0          # grid origin

def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    with open(OUT, 'a') as f: f.write(s + '\n')

def store(key, val):
    d = json.loads(JS.read_text()) if JS.exists() else {}
    d[key] = val
    JS.write_text(json.dumps(d, indent=1, default=float))

# ---------------- cosmology, proper distances ----------------
_z = np.linspace(0, 2.5, 25001)
_f = 1 / np.sqrt(0.3 * (1 + _z) ** 3 + 0.7)
_chi = np.concatenate([[0], np.cumsum((_f[1:] + _f[:-1]) / 2 * np.diff(_z))]) * C / 1e3 / 70.0  # Mpc
chi = lambda z: np.interp(z, _z, _chi)
DA = lambda z: chi(z) / (1 + z)
DM = lambda z: 5 * np.log10(chi(z) * (1 + z)) + 25
# 1/Sigma_crit [pc^2/Msun] = K * Dl[Mpc] * Dls/Ds
KSC = 4 * np.pi * G / C ** 2 * MSUN / PC ** 2 * (1e6 * PC)

# ---------------- law ----------------
def ring_model(M, a0, R1, R2, nR=24, nt=600, rt=1000.):
    """ring-mean Delta Sigma [Msun/pc^2] of a point mass M [Msun] under the law, halo cut at rt kpc"""
    rM = np.sqrt(G * M * MSUN / a0) / KPC
    m = lambda r: M * (np.sqrt(0.25 + (r / rM) ** 2) - 0.5)
    dm = lambda r: M * (r / rM) / np.sqrt(0.25 + (r / rM) ** 2) / rM
    x, w = np.polynomial.legendre.leggauss(nR)
    R = R1 + (R2 - R1) * (x + 1) / 2
    wt = w * R; wt /= wt.sum()
    return (wt * dsig(R, M, m, dm, rt, nt)).sum()

def dsig(R, M, m, dm, rt=1000., nt=600):
    x, w = np.polynomial.legendre.leggauss(nt // 4)
    out = np.zeros(len(R))
    for i, Ri in enumerate(R):
        T = np.arcsinh(np.sqrt(rt ** 2 - Ri ** 2) / Ri)
        t = T * (x + 1) / 2; wt = w * T / 2
        l = Ri * np.sinh(t); dl = Ri * np.cosh(t); r = np.sqrt(Ri ** 2 + l ** 2)
        rho = dm(r) / (4 * np.pi * r ** 2)
        Sig = 2 * (wt * dl * rho).sum()
        M2 = m(Ri) + (wt * dl * dm(r) * (1 - l / r) * l / r).sum()
        out[i] = (M + M2) / (np.pi * Ri ** 2) - Sig
    return out / 1e6

LM = np.arange(9.4, 13.61, 0.05)
_tab = {}
def model(logM, foot):
    """n x 3 ring model"""
    if foot not in _tab:
        _tab[foot] = np.array([[np.log(ring_model(10 ** lm, A0[foot], RINGS[k], RINGS[k + 1])) for k in range(3)] for lm in LM])
    return np.stack([np.exp(np.interp(logM, LM, _tab[foot][:, k])) for k in range(3)], -1)

# ---------------- compiled loops ----------------
CSRC = r'''
#include <math.h>
#define D2R 0.017453292519943295
typedef struct {double cs; int nx, ny; const long *st;} grid;
/* sources sorted by grid cell; ra,dec,e1,e2,w,z,chi */
void shear(long i0,long i1,const double*lra,const double*ldec,const double*lz,const double*lchi,
 const double*sra,const double*sdec,const double*e1,const double*e2,const double*w,const double*zb,const double*schi,
 const long*st,int nx,int ny,double cs,double ra0,double dec0,const double*re,const double*zc,int nz,double ksc,double s2,
 const double*plant,double pl0,double pdl,int npl,double*out){
 for(long i=i0;i<i1;i++){ double dl=lchi[i]/(1+lz[i]); double k2d=1/(dl*1000*D2R); /*deg per kpc*/
  double rm=re[3]*k2d, cd=cos(ldec[i]*D2R);
  int y0=floor((ldec[i]-rm-dec0)/cs),y1=floor((ldec[i]+rm-dec0)/cs);
  int x0=floor((lra[i]-rm/cd*1.01-ra0)/cs),x1=floor((lra[i]+rm/cd*1.01-ra0)/cs);
  if(y0<0)y0=0; if(x0<0)x0=0; if(y1>=ny)y1=ny-1; if(x1>=nx)x1=nx-1;
  for(int y=y0;y<=y1;y++) for(long j=st[(long)y*nx+x0];j<st[(long)y*nx+x1+1];j++){
   if(zb[j]<=lz[i]+zc[0]) continue;
   double dy=sdec[j]-ldec[i], dx=(sra[j]-lra[i])*cos(0.5*(sdec[j]+ldec[i])*D2R);
   double R=sqrt(dx*dx+dy*dy)/k2d; if(R<re[0]||R>=re[3]) continue;
   int k=R<re[1]?0:(R<re[2]?1:2);
   double r2=dx*dx+dy*dy,c2=(dx*dx-dy*dy)/r2,q=2*dx*dy/r2;
   double is=ksc*dl*(1-lchi[i]/schi[j]);
   double a=e1[j],b=s2*e2[j];
   if(plant){ double u=(log(R)-pl0)/pdl; int m=(int)u; if(m>npl-2)m=npl-2; double f=u-m;
     double g=is*((1-f)*plant[i*npl+m]+f*plant[i*npl+m+1]); a=-g*c2; b=-g*q; }
   double et=-(a*c2+b*q), ex=a*q-b*c2;
   for(int z=0;z<nz;z++) if(zb[j]>lz[i]+zc[z]){ double*o=out+((i*nz+z)*3+k)*4;
     o[0]+=w[j]*is*is;o[1]+=w[j]*is*et;o[2]+=w[j]*is*ex;o[3]+=1; }
  }}}
/* count points: disc r<a, ring b..c kpc, |z-zl|<dz(1+zl), mag<rl */
void count(long i0,long i1,const double*lra,const double*ldec,const double*lz,const double*lchi,const double*rl,
 const double*sra,const double*sdec,const double*mag,const double*zs,const long*st,int nx,int ny,double cs,double ra0,double dec0,
 double a,double b,double c,double dz,const long*self,const long*id,double*out){
 for(long i=i0;i<i1;i++){ double dl=lchi[i]/(1+lz[i]); double k2d=1/(dl*1000*D2R);
  double rm=c*k2d, cd=cos(ldec[i]*D2R);
  int y0=floor((ldec[i]-rm-dec0)/cs),y1=floor((ldec[i]+rm-dec0)/cs);
  int x0=floor((lra[i]-rm/cd*1.02-ra0)/cs),x1=floor((lra[i]+rm/cd*1.02-ra0)/cs);
  if(y0<0)y0=0; if(x0<0)x0=0; if(y1>=ny)y1=ny-1; if(x1>=nx)x1=nx-1; if(x1<x0) continue;
  for(int y=y0;y<=y1;y++) for(long j=st[(long)y*nx+x0];j<st[(long)y*nx+x1+1];j++){
   if(mag[j]>=rl[i]||fabs(zs[j]-lz[i])>=dz*(1+lz[i])) continue;
   if(id && id[j]==self[i]) continue;
   double dy=sdec[j]-ldec[i], dx=(sra[j]-lra[i])*cos(0.5*(sdec[j]+ldec[i])*D2R);
   double R=sqrt(dx*dx+dy*dy)/k2d;
   if(R<a) out[2*i]+=1; else if(R>=b&&R<c) out[2*i+1]+=1; }}}
'''
_lib = None
def lib():
    global _lib
    if _lib is None:
        TMP.mkdir(parents=True, exist_ok=True)
        h = hashlib.md5(CSRC.encode()).hexdigest()[:8]
        so = TMP / f'loop_{h}.so'
        if not so.exists():
            (TMP / 'loop.c').write_text(CSRC)
            subprocess.run(['cc', '-O2', '-shared', '-fPIC', '-o', str(so), str(TMP / 'loop.c'), '-lm'], check=True)
        _lib = ctypes.CDLL(str(so))
    return _lib

P = lambda a: None if a is None else a.ctypes.data_as(ctypes.c_void_p)
D, I, L_ = ctypes.c_double, ctypes.c_int, ctypes.c_long

def grid_sort(ra, dec, cs):
    nx, ny = int(round(112 / cs)), int(round(10 / cs))
    k = np.floor((dec - DEC0) / cs).astype(np.int64) * nx + np.floor((ra - RA0) / cs).astype(np.int64)
    o = np.argsort(k, kind='stable')
    st = np.concatenate([[0], np.cumsum(np.bincount(k, minlength=nx * ny))]).astype(np.int64)
    return o, st, nx, ny

def par(fn, n, step=2000):
    with ThreadPoolExecutor(NTH) as ex:
        list(ex.map(lambda i: fn(i, min(n, i + step)), range(0, n, step)))

ca = lambda x: np.ascontiguousarray(x, dtype=np.float64)

def run_shear(S, ra, dec, z, s2, zc=(0.2, 0.3), plant=None):
    ra, dec, z = ca(ra), ca(dec), ca(z); lc = ca(chi(z)); zc = np.array(zc, float)
    out = np.zeros((len(ra), len(zc), 3, 4)); f = lib().shear
    npl = 0 if plant is None else plant.shape[1]
    pl0, pl1 = np.log(RINGS[0]), np.log(RINGS[3])
    def job(a, b):
        f(L_(a), L_(b), P(ra), P(dec), P(z), P(lc), *[P(S[k]) for k in ('ra', 'dec', 'e1', 'e2', 'w', 'zb', 'chi')], P(S['st']),
          I(S['nx']), I(S['ny']), D(S['cs']), D(RA0), D(DEC0), P(RINGS), P(zc), I(len(zc)), D(KSC), D(s2),
          P(plant), D(pl0), D((pl1 - pl0) / max(npl - 1, 1)), I(npl), P(out))
    par(job, len(ra))
    return out

def run_count(Q, ra, dec, z, rl, dz, self_=None):
    ra, dec, z, rl = ca(ra), ca(dec), ca(z), ca(rl); lc = ca(chi(z))
    out = np.zeros((len(ra), 2)); f = lib().count
    se = None if self_ is None else np.ascontiguousarray(self_, dtype=np.int64)
    def job(a, b):
        f(L_(a), L_(b), P(ra), P(dec), P(z), P(lc), P(rl), P(Q['ra']), P(Q['dec']), P(Q['mag']), P(Q['z']), P(Q['st']),
          I(Q['nx']), I(Q['ny']), D(Q['cs']), D(RA0), D(DEC0), D(500), D(2000), D(4000), D(dz), P(se), P(Q['id'] if se is not None else None), P(out))
    par(job, len(ra))
    return out

def cell(ra, dec):
    return np.clip(np.floor((dec - DEC0) * 10 + 1e-9), 0, 99).astype(int) * 1120 + np.clip(np.floor((ra - RA0) * 10 + 1e-9), 0, 1119).astype(int)

def fine(ra, dec, n=50):
    return np.clip(np.floor((dec - DEC0) * n + 1e-9), 0, 10 * n - 1).astype(int) * 112 * n + np.clip(np.floor((ra - RA0) * n + 1e-9), 0, 112 * n - 1).astype(int)

def shares(ra, dec, z, ok, cell=cell):
    """usable share of the 500 kpc circle and of the 2 to 4 Mpc ring"""
    g = np.pi * (3 - np.sqrt(5))
    def pts(n, a, b):
        i = np.arange(n) + .5; r = np.sqrt(a * a + (b * b - a * a) * i / n); return r * np.cos(g * i), r * np.sin(g * i)
    out = np.zeros((len(ra), 2)); k = 1 / (DA(z) * 1000 * np.pi / 180)
    for j, (n, a, b) in enumerate([(200, 0, 500.), (600, 2000., 4000.)]):
        px, py = pts(n, a, b)
        for i in range(0, len(ra), 5000):
            s = slice(i, i + 5000)
            y = dec[s, None] + py * k[s, None]; x = ra[s, None] + px * k[s, None] / np.cos(np.radians(y))
            out[s, j] = ok[cell(x, y)].mean(1)
    return out

def load_desi():
    from astropy.io import fits
    d = fits.open(EXT / 'desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits', memmap=True)[1].data
    ra, dec = np.array(d['RA'], float), np.array(d['DEC'], float)
    m = (ra > RA0 + .01) & (ra < RA0 + 111.9) & (dec > DEC0 + .001) & (dec < 4.99)
    return {n: np.array(d[c][m]).astype(float) for n, c in dict(ra='RA', dec='DEC', z='Z', M='ABS_MAG_R', r='APP_MAG_R', flag='Z_ASSIGNED_FLAG', red='QUIESCENT', lm='LOGMSTAR').items()}

def lam(cat, ra, dec, z, sh, self_, dzd=0.04):
    rl = np.minimum(DM(z) - 20.3 + 1.2 * z, 22.6)
    cd = run_count(cat['desi'], ra, dec, z, np.minimum(rl, 19.5), dzd, self_)
    ck = run_count(cat['kids'], ra, dec, z, rl, 0.08)
    f = 0.25 / 12; sh = sh if isinstance(sh, tuple) else (sh, sh)
    return np.stack([c[:, 0] / np.maximum(s[:, 0], .3) - f * c[:, 1] / np.maximum(s[:, 1], .3) for c, s in zip((cd, ck), sh)], 1)

def prep():
    OUT.write_text(''); JS.unlink(missing_ok=True)
    say('== prep: positions, redshifts, magnitudes, star masses only')
    a = np.load(EXT / 'fsk1/legacy_north.npy', mmap_mode='r')
    ra, dec = np.array(a[0]), np.array(a[1])
    n1 = np.bincount(cell(ra, dec), minlength=112000)
    s = np.load(EXT / 'gap1/src_north.npy', mmap_mode='r')
    n0 = np.bincount(cell(np.array(s[0]), np.array(s[1])), minlength=112000)
    ok = n1 >= 60; fresh = ok & (n0 == 0); old = ok & (n0 >= 60)
    ar = 0.01 * np.cos(np.radians(DEC0 + (np.arange(112000) // 1120 + .5) / 10))
    say('usable sq deg: fresh %.1f old %.1f all Legacy %.1f' % (ar[fresh].sum(), ar[old].sum(), ar[ok].sum()))
    yy = np.arange(112000) // 1120
    inner = fresh & (yy >= 25) & (yy < 65)
    say('fresh cells inside dec -2.5..1.5: %d of %d' % (inner.sum(), fresh.sum()))
    # sorted source file, float64
    o, st, nx, ny = grid_sort(ra, dec, 0.05)
    S = np.empty((8, len(o)))
    for i in range(6): S[i] = np.array(a[i])[o]
    S[6] = chi(S[5]); S[7] = np.array(a[6])[o]
    np.save(TMP / 'src.npy', S); np.save(TMP / 'src_st.npy', st)
    # finer masks for the counts: Legacy 0.02 degree cells with at least 3 sources (14 is typical); DESI 0.02 degree cells with 3 rows within 0.12 degree
    mkf = np.bincount(fine(ra, dec), minlength=500 * 5600) >= 3
    d = load_desi()
    gy, gx = np.divmod(np.arange(500 * 5600), 5600); gp = np.stack([RA0 + (gx + .5) / 50, DEC0 + (gy + .5) / 50], 1)
    md = cKDTree(np.stack([d['ra'], d['dec']], 1)).query(gp, k=3, workers=NTH)[0][:, 2] < .12
    say('Legacy cells of 0.1 degree that are usable: share with DESI coverage %.3f; share of fine cells filled %.3f' % (md[fine(*[np.array(q) for q in (RA0 + (np.where(ok)[0] % 1120 + .5) / 10, DEC0 + (np.where(ok)[0] // 1120 + .5) / 10)])].mean(), mkf[np.repeat(np.repeat(ok.reshape(100, 1120), 5, 0), 5, 1).ravel()].mean()))
    say('DESI rows near the strip', len(d['ra']))
    # DESI coverage of the usable cells, on 0.5 degree blocks
    nd = np.bincount(cell(d['ra'], d['dec']), minlength=112000).reshape(100, 1120)
    blk = lambda x: x.reshape(20, 5, 224, 5).sum((1, 3))
    for nm, mk in (('fresh', fresh), ('old', old)):
        b = blk((nd * mk.reshape(100, 1120)).astype(float)); c = blk(mk.reshape(100, 1120).astype(float)); g = c >= 10
        q = b[g] / c[g]; say(nm, 'DESI rows per 0.01 sq deg, percentiles 0 5 50 95 100 of half-degree blocks', np.percentile(q, [0, 5, 50, 95, 100]).round(1))
    cat = {}
    k = d['r'] < 19.5
    o, st, nx, ny = grid_sort(d['ra'][k], d['dec'][k], 0.1); idx = np.where(k)[0][o]
    cat['desi'] = dict(ra=d['ra'][idx], dec=d['dec'][idx], mag=d['r'][idx], z=d['z'][idx], id=idx.astype(np.int64), st=st, nx=nx, ny=ny, cs=.1)
    k = S[7] < 22.6; q = S[:, k]
    o, st, nx, ny = grid_sort(q[0], q[1], 0.1)
    cat['kids'] = dict(ra=ca(q[0][o]), dec=ca(q[1][o]), mag=ca(q[7][o]), z=ca(q[5][o]), id=None, st=st, nx=nx, ny=ny, cs=.1)
    # lenses
    cc = cell(d['ra'], d['dec']); sky = np.where(fresh[cc], 1, np.where(old[cc], 0, -1))
    m = (sky >= 0) & np.isin(d['flag'], [0, -1]) & (d['z'] > .1) & (d['z'] < .5) & (d['lm'] > 10.6) & (d['lm'] < 11.6)
    cand = np.where(m)[0]
    xyz = lambda r, e: np.stack([np.cos(np.radians(e)) * np.cos(np.radians(r)), np.cos(np.radians(e)) * np.sin(np.radians(r)), np.sin(np.radians(e))], 1)
    t = cKDTree(xyz(d['ra'], d['dec']))
    th = 1.0 / DA(d['z'][cand]); nb = t.query_ball_point(xyz(d['ra'][cand], d['dec'][cand]), 2 * np.sin(th / 2), workers=NTH)
    cen = np.array([not np.any((d['M'][n] < d['M'][c]) & (np.abs(d['z'][n] - d['z'][c]) < .005 * (1 + d['z'][c]))) for n, c in zip(map(np.array, nb), cand)])
    L = cand[cen]
    lens = {k: d[k][L] for k in d}; lens['sky'] = sky[L]
    h = (lens['lm'] > 10.9) & (lens['lm'] < 11.3)
    cnt = {f'{n}_{c}': int((h & (lens['sky'] == i) & (lens['red'] == j)).sum()) for i, n in ((1, 'fresh'), (0, 'old')) for j, c in ((1, 'red'), (0, 'blue'))}
    say('headline lenses', cnt, '| criteria scouted 9698 3784 24535 9825'); store('counts', cnt)
    sh = shares(lens['ra'], lens['dec'], lens['z'], ok)
    lens['lamD0'], lens['lamK0'] = lam(cat, lens['ra'], lens['dec'], lens['z'], sh, L).T   # coarse version, extra row only
    sh = (shares(lens['ra'], lens['dec'], lens['z'], md, fine), shares(lens['ra'], lens['dec'], lens['z'], mkf, fine)); shc, sh_ = sh, sh[0]
    for nm, x in zip(('DESI', 'KiDS'), shc): say(nm, 'fine share: circle p1 %.2f mean %.3f; ring p1 %.2f mean %.3f' % (np.percentile(x[:, 0], 1), x[:, 0].mean(), np.percentile(x[:, 1], 1), x[:, 1].mean()))
    sh = sh_; say('usable share: circle min %.2f p1 %.2f; ring min %.2f p1 %.2f' % (sh[:, 0].min(), np.percentile(sh[:, 0], 1), sh[:, 1].min(), np.percentile(sh[:, 1], 1)))
    for i, n in ((1, 'fresh'), (0, 'old')): say(n, 'mean share circle, ring', sh[lens['sky'] == i].mean(0).round(3))
    lens['lamD'], lens['lamK'] = lam(cat, lens['ra'], lens['dec'], lens['z'], shc, L).T
    lens['lamD5'] = lam(cat, lens['ra'], lens['dec'], lens['z'], shc, L, .005)[:, 0]
    # randoms, 3 per lens, on the usable cells of the same sky
    rng = np.random.default_rng(20261222); R = {k: [] for k in ('ra', 'dec', 'z', 'sky', 'h')}
    for i, mk in ((0, old), (1, fresh)):
        s_ = lens['sky'] == i; n = 3 * s_.sum(); ids = np.where(mk)[0]
        c = rng.choice(ids, 3 * n, p=ar[ids] / ar[ids].sum()); x, y = RA0 + (c % 1120 + rng.random(3 * n)) / 10, DEC0 + (c // 1120 + rng.random(3 * n)) / 10
        g = np.where(md[fine(x, y)])[0][:n]; assert len(g) == n   # where DESI has data
        R['ra'].append(x[g]); R['dec'].append(y[g])
        R['z'].append(np.repeat(lens['z'][s_], 3)); R['sky'].append(np.full(n, i)); R['h'].append(np.repeat(h[s_] & (lens['red'][s_] == 1), 3))
    R = {k: np.concatenate(v) for k, v in R.items()}
    rs = (shares(R['ra'], R['dec'], R['z'], md, fine), shares(R['ra'], R['dec'], R['z'], mkf, fine))
    R['lamD'], R['lamK'] = lam(cat, R['ra'], R['dec'], R['z'], rs, np.full(len(R['ra']), -1)).T
    np.savez(TMP / 'lens.npz', **lens); np.savez(TMP / 'rand.npz', **R)
    for i, n in ((1, 'fresh'), (0, 'old')):
        k = h & (lens['sky'] == i) & (lens['red'] == 1)
        say(n, 'red: median z %.3f, mean log M %.3f; mean Lambda DESI %.2f KiDS %.2f' % (np.median(lens['z'][k]), lens['lm'][k].mean(), lens['lamD'][k].mean(), lens['lamK'][k].mean()))
        k = (R['sky'] == i) & R['h'] & (rs[1][:, 0] > .3); pt = np.digitize(R['ra'][k], np.quantile(R['ra'][k], np.arange(1, 20) / 20))
        res = {}
        for nm, v in (('total', R['lamD'][k] + R['lamK'][k]), ('DESI', R['lamD'][k]), ('KiDS', R['lamK'][k])):
            j = np.array([v[pt != p].mean() for p in range(20)]); e = np.sqrt(19 / 20 * ((j - j.mean()) ** 2).sum())
            res[nm] = [v.mean(), e, v.mean() / e]; say('KA3', n, nm, 'mean Lambda at random points %.4f +- %.4f (%.1f errors)' % tuple(res[nm]))
        store('KA3_' + n, res)

def load_src():
    S = np.load(TMP / 'src.npy', mmap_mode='r')
    d = {n: np.array(S[i]) for i, n in enumerate(('ra', 'dec', 'e1', 'e2', 'w', 'zb', 'chi'))}
    d.update(st=np.load(TMP / 'src_st.npy'), nx=2240, ny=200, cs=.05); return d

# ---------------- analysis ----------------
class Set:
    """lens rows of one sky with loop sums, and its random points"""
    def __init__(s, sky):
        l = np.load(TMP / 'lens.npz'); r = np.load(TMP / 'rand.npz')
        k = l['sky'] == sky; s.l = {n: l[n][k] for n in l.files}; s.sky = sky
        s.sum = np.load(TMP / f'sum_{sky}.npy'); s.rsum = np.load(TMP / f'rsum_{sky}.npy')
        s.rz = r['z'][r['sky'] == sky]; s.rra = r['ra'][r['sky'] == sky]
        h = s.base(); s.edges = np.quantile(s.l['ra'][h], np.arange(1, 20) / 20)
        s.pt = np.digitize(s.l['ra'], s.edges); s.rpt = np.digitize(s.rra, s.edges)
        s.sl = np.floor((s.l['z'] - .1) / .05).astype(int).clip(0, 7); s.rsl = np.floor((s.rz - .1) / .05).astype(int).clip(0, 7)
        s.mod = {f: model(s.l['lm'], f) for f in A0}
        s.Lam = s.l['lamD'] + s.l['lamK']
    def base(s, lo=10.9, hi=11.3, red=1): return (s.l['lm'] > lo) & (s.l['lm'] < hi) & (s.l['red'] == red)
    def quart(s, k, Lam=None, n=4):
        Lam = s.Lam if Lam is None else Lam; q = np.full(len(k), -1)
        for z in range(8):
            i = np.where(k & (s.sl == z))[0]
            if len(i): q[i] = np.minimum(((rankdata(Lam[i], 'ordinal') - 1) * n / len(i)).astype(int), n - 1)
        return q
    def stack(s, q, n, zc=0, col=1, wt=None, data=None, rnd=True, lm_shift=None):
        """D[n,3], model{foot}[n,3], each with 21 rows: 0 = all, 1..20 = one patch left out"""
        data = s.sum if data is None else data
        k = q >= 0; w = np.ones(k.sum()) if wt is None else wt[k]
        W, T = data[k, zc, :, 0] * w[:, None], data[k, zc, :, col] * w[:, None]
        g = (q[k] * 20 + s.pt[k]) * 8 + s.sl[k]
        b = lambda g, v, m: np.stack([np.bincount(g, v[:, j], m) for j in range(3)], -1)
        loo = lambda x: np.concatenate([x.sum(1, keepdims=True), x.sum(1, keepdims=True) - x], 1)  # patch axis = 1
        N = n * 160
        W1 = loo(b(g, W, N).reshape(n, 20, 8, 3)); T1 = loo(b(g, T, N).reshape(n, 20, 8, 3))
        tot = W1.sum(2); Dv = T1.sum(2) / tot
        if rnd:
            gr = s.rpt * 8 + s.rsl
            Wr = loo(b(gr, s.rsum[:, zc, :, 0], 160).reshape(1, 20, 8, 3)); Tr = loo(b(gr, s.rsum[:, zc, :, col], 160).reshape(1, 20, 8, 3))
            sr = np.divide(Tr, Wr, out=np.zeros_like(Tr), where=Wr > 0); Dv = Dv - (W1 * sr).sum(2) / tot
        Mv = {}
        for f in A0:
            mm = s.mod[f] if lm_shift is None else model(s.l['lm'] + lm_shift, f)
            Mv[f] = loo(b(q[k] * 20 + s.pt[k], W * mm[k], n * 20).reshape(n, 20, 3)) / tot
        return Dv, Mv   # [n,21,3]

jcov = lambda J: 19 / 20 * (J - J.mean(0)).T @ (J - J.mean(0))
hart = lambda p: (20 - p - 2) / 19.

def ring_weights(D, M, rings):
    r = (D[0] / M[0])[:, rings]          # 21 x nring, ratio to N = 1
    c = np.linalg.inv(jcov(r[1:])); w = c.sum(0) / c.sum(); return w

def slope(A):
    n = len(A); x = np.arange(n) - (n - 1) / 2.
    s = (x[:, None] * A).sum(0) / (x ** 2).sum()
    return s if n == 4 else s / 2.   # halves are two quarters apart

def climb(S, k, Lam=None, n=4, zc=0, col=1, rings=(0, 1, 2), wt=None, q=None, data=None, rnd=True, wfix=None, full=False):
    rings = list(rings); q = S.quart(k, Lam, n) if q is None else q
    Dq, Mq = S.stack(q, n, zc, col, wt, data, rnd)
    Da, Ma = S.stack(np.where(q >= 0, 0, -1), 1, zc, 1, wt, data, rnd)
    o = {}
    for f in A0:
        w = ring_weights(Da, Ma[f], rings) if wfix is None else wfix[f]
        A = (Dq / Mq[f])[:, :, rings] @ w
        s = slope(A); J = jcov(A[:, 1:].T); al = (Da / Ma[f])[0][:, rings] @ w
        se = np.sqrt(19 / 20 * ((s[1:] - s[1:].mean()) ** 2).sum())
        o[f] = dict(s=s[0], es=se, A=A[:, 0].tolist(), eA=np.sqrt(np.diag(J)).tolist(), w=w.tolist(), Aall=al[0], eAall=float(np.sqrt(jcov(al[1:, None])[0, 0])))
        if full: o[f].update(J=J, D=Dq[:, 0].tolist(), eD=[np.sqrt(np.diag(jcov(Dq[i, 1:]))).tolist() for i in range(n)], M=Mq[f][:, 0].tolist())
    return o

def fitN(S, q, n):
    """N by least squares on the three rings, covariance of each quarter's own jackknife; error from delete-one refits"""
    grid = np.arange(-.9, 1.51, .1); D, _ = S.stack(q, n); out = {f: [] for f in A0}
    mods = [S.stack(q, n, lm_shift=g)[1] for g in grid]
    # common covariance shape: mean over quarters
    Ci = np.linalg.inv(np.mean([jcov(D[i, 1:]) for i in range(n)], 0))
    fine = np.arange(-.9, 1.5, .002)
    for f in A0:
        for i in range(n):
            b = []
            for p in range(21):
                M = np.exp(np.stack([np.interp(fine, grid, np.log([m[f][i, p, r] for m in mods])) for r in range(3)], -1))
                d = D[i, p] - M; b.append(10 ** fine[np.argmin(np.einsum('ij,jk,ik->i', d, Ci, d))])
            b = np.array(b); out[f].append([b[0], np.sqrt(19 / 20 * ((b[1:] - b[1:].mean()) ** 2).sum())])
    return out

def word(s, e, so, eo):
    if s - 2 * e > 0: return 'CLIMB REPEATS' + (', WEAKER THAN BEFORE' if so - s > 2 * np.hypot(e, eo) else '')
    return 'NO CLIMB' if s + 2 * e < so else 'NOT SETTLED'

def massw(S, k, q):
    w = np.zeros(len(k)); b = np.floor((S.l['lm'] - 10.9) / .04).astype(int); tot = np.bincount(b[k], minlength=10) / k.sum()
    for i in range(4):
        m = q == i; h = np.bincount(b[m], minlength=10) / m.sum(); w[m] = (tot / np.maximum(h, 1e-9))[b[m]]
    return w

def near_group(S):
    """within 1 Mpc on the sky (any redshift within 0.02 (1+z)) of an eRASS1, eFEDS or PSZ2 system"""
    from astropy.io import fits
    ra, dec, z = [], [], []
    d = fits.open(REPO / 'real_research/data/erass1cl_primary_v3.2.fits')[1].data
    c = {x.upper(): x for x in d.names}; zc = c.get('BEST_Z', c.get('Z'))
    ra += list(d[c['RA']]); dec += list(d[c['DEC']]); z += list(d[zc]); n = [len(ra)]
    for fn in ('efeds_bahar2022_table2.tsv', 'psz2_union.tsv'):
        r_ = tsv(REPO / 'real_research/data' / fn); ra += r_[0]; dec += r_[1]; z += r_[2]; n.append(len(r_[0]))
    ra, dec, z = map(lambda x: np.array(x, float), (ra, dec, z)); g = np.isfinite(z) & (z > 0) & (np.abs(dec) < 7); ra, dec, z = ra[g], dec[g], z[g]
    out = np.zeros(len(S.l['ra']), bool)
    for a, b, c in zip(ra, dec, z):
        r = np.hypot((S.l['ra'] - a) * np.cos(np.radians(b)), S.l['dec'] - b) * np.pi / 180 * DA(S.l['z'])
        out |= (r < 1) & (np.abs(S.l['z'] - c) < .02 * (1 + c))
    return out, n

def tsv(fn):
    from astropy.coordinates import SkyCoord
    rows = [l.rstrip('\n').split('\t') for l in open(fn, errors='replace') if l.strip() and not l.startswith('#')]
    hd = [x.strip() for x in rows[0]]; f = {x.lower(): i for i, x in enumerate(hd)}
    ir = next(f[x] for x in ('_raj2000', 'raj2000', 'ra_icrs', 'ra') if x in f); idc = next(f[x] for x in ('_dej2000', 'dej2000', 'de_icrs', 'dec') if x in f)
    iz = next(f[x] for x in ('z', 'redshift', 'zspec') if x in f); o = [[], [], []]
    for r in rows[1:]:
        try: v = [float(r[ir]), float(r[idc])]
        except (ValueError, IndexError): continue
        try: zz = float(r[iz])
        except (ValueError, IndexError): zz = np.nan
        for a, b in zip(o, v + [zz]): a.append(b)
    return o

def stress(S):
    k = S.base(); q = S.quart(k); r = {}
    r['DESI window 0.005'] = climb(S, k, S.l['lamD5'] + S.l['lamK'])
    r['sources z + 0.3'] = climb(S, k, zc=1)
    r['one mass histogram'] = climb(S, k, q=q, wt=massw(S, k, q))
    ng, n = near_group(S); r['no lens near X-ray or SZ group'] = climb(S, k & ~ng); r['_removed'] = int((k & ng).sum()); r['_group rows'] = n
    r['mass 10.6 to 11.3'] = climb(S, S.base(10.6, 11.3))
    r['halves'] = climb(S, k, n=2)
    r['flag 0 only'] = climb(S, k & (S.l['flag'] == 0))
    for j, nm in enumerate(('60-100', '100-160', '160-250')): r['without ring ' + nm] = climb(S, k, rings=[i for i in range(3) if i != j])
    # extra rows of this program, not in the frozen list
    r['extra: DESI count only'] = climb(S, k, S.l['lamD']); r['extra: KiDS count only'] = climb(S, k, S.l['lamK'])
    r['extra: coarse 0.1 degree shares'] = climb(S, k, S.l['lamD0'] + S.l['lamK0'])
    r['extra: no random points taken off'] = climb(S, k, rnd=False)
    r['extra: boost applied'] = boosted(S, k, q)
    return r

def boost(S, q, n, zc=0):
    """source weight per lens over weight per random point, matched in redshift slice"""
    B = np.zeros((n, 3)); wr = np.stack([[S.rsum[S.rsl == z, zc, r, 0].mean() for r in range(3)] for z in range(8)])
    for i in range(n):
        k = q == i; B[i] = S.sum[k, zc, :, 0].sum(0) / wr[S.sl[k]].sum(0)
    return B

def boosted(S, k, q):
    B = boost(S, q, 4); d = S.sum.copy(); m = q >= 0; d[m, 0, :, 1] *= B[q[m]]; return climb(S, k, q=q, data=d)

def show(nm, o, so=None):
    for f in A0:
        x = o[f]; s = '%-34s %-9s s = %+.3f +- %.3f  A = %s' % (nm, f, x['s'], x['es'], ' '.join('%.2f+-%.2f' % t for t in zip(x['A'], x['eA'])))
        if so: s += '  | ' + word(x['s'], x['es'], so[f]['s'], so[f]['es'])
        say(s)

def clean(o):
    return {f: {a: b for a, b in v.items() if a != 'J'} for f, v in o.items() if f in A0}

def shuffle(S, k, nd=300, seed=5):
    rng = np.random.default_rng(seed); c = np.floor((S.l['lm'] - 10.9) / .1).astype(int) * 8 + S.sl; i = np.where(k)[0]; v = {f: [] for f in A0}
    for _ in range(nd):
        o = np.lexsort((rng.random(len(i)), c[i])); base = np.argsort(c[i], kind='stable'); La = S.Lam.copy(); La[i[base]] = S.Lam[i[o]]
        r = climb(S, k, La)
        for f in A0: v[f].append(r[f]['s'])
    return {f: [np.mean(v[f]), np.std(v[f])] for f in A0}

def planted(S, src, ra, dec, k, s2):
    """known answer: every source round a lens carries exactly the law's shear at N = 1"""
    x = np.exp(np.linspace(np.log(60), np.log(250), 40)); o = {}
    for f in A0:
        lm = S.l['lm']; t = []
        for g in np.arange(10.5, 11.66, .05):
            M = 10 ** g; rM = np.sqrt(G * M * MSUN / A0[f]) / KPC
            t.append(np.log(dsig(x, M, lambda r: M * (np.sqrt(.25 + (r / rM) ** 2) - .5), lambda r: M * (r / rM) / np.sqrt(.25 + (r / rM) ** 2) / rM)))
        t = np.array(t); gg = np.arange(10.5, 11.66, .05)[:len(t)]
        pl = ca(np.exp(np.stack([np.interp(lm, gg, t[:, j]) for j in range(40)], 1)))
        d = np.zeros_like(S.sum); d[k] = run_shear(src, ra[k], dec[k], S.l['z'][k], s2, plant=ca(pl[k])); r = climb(S, k, data=d, rnd=False); o[f] = dict(A=r[f]['A'], s=r[f]['s'])
    return o

def cross(S, k):
    q = S.quart(k); D, _ = S.stack(q, 4, col=2); r = climb(S, k, col=2, full=True); o = {}
    Da, _ = S.stack(np.where(k, 0, -1), 1, col=2)
    c = Da[0, 0] @ np.linalg.inv(jcov(Da[0, 1:])) @ Da[0, 0] * hart(3); o['all red, 3 rings'] = float(chi2.sf(c, 3))
    for i in range(4): c = D[i, 0] @ np.linalg.inv(jcov(D[i, 1:])) @ D[i, 0] * hart(3); o['quarter %d' % (i + 1)] = float(chi2.sf(c, 3))
    for f in A0: o['climb ' + f] = [r[f]['s'], r[f]['es'], float(chi2.sf((r[f]['s'] / r[f]['es']) ** 2, 1))]
    return o, r

def headline(S, tag):
    k = S.base(); q = S.quart(k); h = climb(S, k, q=q, full=True); show(tag + ' red', h)
    for f in A0:
        say('   ring weights', np.round(h[f]['w'], 3), 'all red A = %.3f +- %.3f' % (h[f]['Aall'], h[f]['eAall']))
    for i in range(4): say('   quarter %d n %d Lambda median %.2f  signal %s model(can) %s' % (i + 1, (q == i).sum(), np.median(S.Lam[q == i]), ' '.join('%.2f+-%.2f' % t for t in zip(h['canonical']['D'][i], h['canonical']['eD'][i])), np.round(h['canonical']['M'][i], 2)))
    N = fitN(S, q, 4)
    for f in A0: say('   N by quarter', f, ' '.join('%.2f+-%.2f' % tuple(x) for x in N[f]))
    N2 = fitN(S, S.quart(k, n=2), 2)
    for f in A0: say('   N by half', f, ' '.join('%.2f+-%.2f' % tuple(x) for x in N2[f]))
    say('   boost by quarter', boost(S, q, 4).round(3).tolist())
    b = climb(S, S.base(red=0)); show(tag + ' blue', b)
    return dict(red=clean(h), blue=clean(b), N=N, Nhalf=N2), h

def old():
    say('\n== old sky'); src = load_src(); l = np.load(TMP / 'lens.npz'); r = np.load(TMP / 'rand.npz')
    k = l['sky'] == 0; t = k & (l['lm'] > 11.3) & (l['lm'] < 11.6); res = {}
    for s2 in (1., -1.):
        o = run_shear(src, l['ra'][t], l['dec'][t], l['z'][t], s2)[:, 0].sum(0); e = 1 / np.sqrt(o[:, 0]) * .27
        res[s2] = o[:, 1] / o[:, 0]; say('sign test, massive old-sky lenses n %d, e2 sign %+d: tangential %s cross %s' % (t.sum(), s2, res[s2].round(2), (o[:, 2] / o[:, 0]).round(2)))
    s2 = max(res, key=lambda x: res[x].mean()); assert res[s2].mean() > 0; say('e2 sign kept: %+d' % s2); store('e2_sign', s2)
    np.save(TMP / 'sum_0.npy', run_shear(src, l['ra'][k], l['dec'][k], l['z'][k], s2)); k = r['sky'] == 0
    np.save(TMP / 'rsum_0.npy', run_shear(src, r['ra'][k], r['dec'][k], r['z'][k], s2))
    S = Set(0); d, h = headline(S, 'old')
    for f in A0: say('KA1', f, 's_old over its error %.1f' % (h[f]['s'] / h[f]['es']))
    st = stress(S); say('lenses near groups removed', st.pop('_removed'), 'group table rows', st.pop('_group rows'))
    for n, x in st.items(): show('old ' + n, x)
    d['stress'] = {n: clean(x) for n, x in st.items()}; store('old', d)

def controls():
    s2 = json.loads(JS.read_text())['e2_sign']; src = load_src(); l = np.load(TMP / 'lens.npz'); r = np.load(TMP / 'rand.npz')
    say('\n== controls, before any tangential signal of the fresh sky is read')
    k = l['sky'] == 1; np.save(TMP / 'sum_1.npy', run_shear(src, l['ra'][k], l['dec'][k], l['z'][k], s2))
    k = r['sky'] == 1; np.save(TMP / 'rsum_1.npy', run_shear(src, r['ra'][k], r['dec'][k], r['z'][k], s2))
    J = json.loads(JS.read_text()); O = J['old']['red']
    for i, n in ((0, 'old'), (1, 'fresh')):
        S = Set(i); b = S.base(); p = planted(S, src, S.l['ra'], S.l['dec'], b, s2); say('KA2 planted N = 1', n, {f: np.round(p[f]['A'], 4).tolist() for f in A0}); store('KA2_' + n, p)
        if i == 1:   # cross and power must not depend on the fresh tangential signal: ring weights come from the old sky
            _S, _c = S, climb; w = {f: np.array(O[f]['w']) for f in A0}
            rr = climb(S, b, col=2, wfix=w, full=True); q = S.quart(b); Dx, _ = S.stack(q, 4, col=2); Da, _ = S.stack(np.where(b, 0, -1), 1, col=2); c = {}
            for nm, dd in [('all red', Da[0])] + [('quarter %d' % (j + 1), Dx[j]) for j in range(4)]:
                c[nm] = float(chi2.sf(dd[0] @ np.linalg.inv(jcov(dd[1:])) @ dd[0] * hart(3), 3))
            for f in A0: c['climb ' + f] = [rr[f]['s'], rr[f]['es'], float(chi2.sf((rr[f]['s'] / rr[f]['es']) ** 2, 1))]
        else: c, _ = cross(S, b)
        say('KA4 cross shear', n, {a: np.round(v, 3).tolist() for a, v in c.items()}); store('KA4_' + n, c)
    for f in A0:   # power with the cross-shear covariance of the fresh quarters
        rng = np.random.default_rng(11); Ld = np.linalg.cholesky(rr[f]['J'] + 1e-12 * np.eye(4)); so, eo, e = O[f]['s'], O[f]['es'], rr[f]['es']; o = {}
        for nm, sl in (('C', so), ('F', 0.)):
            w = [word(slope((sl * (np.arange(4) - 1.5) + Ld @ rng.standard_normal(4))[:, None])[0], e, so, eo).split(',')[0] for _ in range(2000)]
            o[nm] = {x: w.count(x) / 2000 for x in ('CLIMB REPEATS', 'NOT SETTLED', 'NO CLIMB')}
        say('twins', f, o, 'expected error of s %.3f' % e); store('twins_' + f, o)
    S = Set(0); s = shuffle(S, S.base()); say('KA5 old, crowding shuffled, 300 draws: mean climb, scatter', {f: np.round(v, 3).tolist() for f, v in s.items()}); store('KA5_old', s)

def fresh():
    J = json.loads(JS.read_text()); assert 'twins_alt' in J and 'fresh' not in J, 'order: controls first, fresh once'
    O = J['old']; say('\n== fresh sky, read once'); S = Set(1); d, h = headline(S, 'fresh'); d['word'] = {}
    for f in A0:
        d['word'][f] = word(h[f]['s'], h[f]['es'], O['red'][f]['s'], O['red'][f]['es'])
        say('WORD', f, d['word'][f], '| s_old - s = %.3f = %.1f joint errors' % (O['red'][f]['s'] - h[f]['s'], (O['red'][f]['s'] - h[f]['s']) / np.hypot(O['red'][f]['es'], h[f]['es'])))
    st = stress(S); say('lenses near groups removed', st.pop('_removed'), 'group table rows', st.pop('_group rows'))
    say('stress words use the headline s_old'); 
    for n, x in st.items(): show('fresh ' + n, x, O['red'])
    d['stress'] = {n: clean(x) for n, x in st.items()}
    for f in A0:
        d['fragile_' + f] = [n for n, x in st.items() if word(x[f]['s'], x[f]['es'], O['red'][f]['s'], O['red'][f]['es']).split(',')[0] != d['word'][f].split(',')[0]]
        alt = [n for n, x in st.items() if word(x[f]['s'], x[f]['es'], O['stress'][n][f]['s'], O['stress'][n][f]['es']).split(',')[0] != d['word'][f].split(',')[0]]
        say('rows that change the word', f, d['fragile_' + f], '; with the same row of the old sky as s_old', alt)
    for nm, m in (('z below 0.3', S.l['z'] < .3), ('z above 0.3', S.l['z'] >= .3)): x = climb(S, S.base() & m); show('fresh ' + nm, x); d[nm] = clean(x)
    c, _ = cross(S, S.base()); say('KA4 fresh again with its own weights', {a: np.round(v, 3).tolist() for a, v in c.items()})
    s = shuffle(S, S.base()); say('KA5 fresh', {f: np.round(v, 3).tolist() for f, v in s.items()}); store('KA5_fresh', s)
    store('fresh', d)

if __name__ == '__main__':
    np.seterr(divide='raise', invalid='raise')
    {'prep': prep, 'old': old, 'controls': controls, 'fresh': fresh}[sys.argv[1]]()
