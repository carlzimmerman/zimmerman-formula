"""Sources of the 638 blocks: calibrated, sorted in cells; usable cells with all blocks and with WFI7's blocks alone."""
from common import *
need = np.load('_external_data/sup1/need.npy')
old = set(x.replace('.npy', '') for x in open('_external_data/wfi7/blocks.txt').read().split())
fs = []
for f in sorted(glob.glob('_external_data/sup2/raw/*.npy')):
    if '.tmp' in f: continue
    n = os.path.basename(f)[:-4]; a, b = map(int, n.split('_'))
    if ((need >= a) & (need <= b)).any(): fs.append((f, n in old))
A = [np.load(f) for f, _ in fs]; o = np.repeat([k for _, k in fs], [len(a) for a in A]); A = np.concatenate(A)
print('blocks', len(fs), 'old', sum(k for _, k in fs), 'of', len(old), 'shapes', len(A), 'old', o.sum())
ra = A[:, 0]/1e5; dec = A[:, 1]/1e5; b = (A[:, 5]-1).astype(np.int8); reg = south(ra)
cell = np.floor((dec+90)*10).astype(np.int64)*3600+np.floor(ra*10).astype(np.int64) % 3600
R = np.stack([RESP[r]*(1+MB[r]) for r in (0, 1)])[reg, b]
q = np.argsort(cell, kind='stable')
def sv(n, x): np.save(BIG+n, x)
sv('s_ra', ra[q]); sv('s_dec', dec[q]); sv('s_bin', b[q])
sv('s_g1', (A[:, 2]/1e4/R)[q].astype(np.float32)); sv('s_g2', (A[:, 3]/1e4/R)[q].astype(np.float32))
sv('s_w', (A[:, 4]/100*R*R)[q].astype(np.float32))
cnt = np.bincount(cell, minlength=1800*3600); sv('s_start', np.concatenate([[0], np.cumsum(cnt)]).astype(np.int64))
print('shapes per bin', np.bincount(b), 'south', reg.sum(), 'rms shape', (A[:, 2]/1e4/R).std())
print('distinct places', len(np.unique(A[:, 0].astype(np.int64)*4*10**7+A[:, 1]+2*10**7)))
area = np.cos(np.radians((np.arange(1800)+.5)/10-90))[:, None]*.01
s = np.load('_external_data/fsk1/sky.npz'); kids = np.zeros((1800, 3600), bool)
K = (s['FRESH'] | s['OLD']).T; kids[830:830+140, 1200:1200+1250] = K
def usable(c):
    c = c.reshape(1800, 3600); d = c/area; m = np.median(d[c > 20]); return (d >= m/4) & ~kids, m
U, m = usable(cnt); U0, m0 = usable(np.bincount(cell[o], minlength=1800*3600))
print('median per sq deg', m, m0, 'usable sq deg', (U*area).sum(), (U0*area).sum(), 'kids cells', K.sum())
np.savez(BIG+'cells.npz', U=U, U0=U0, cnt=cnt.reshape(1800, 3600), kids=kids)
