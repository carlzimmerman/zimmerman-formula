"""TCL4 blind: how much higher k_run may be before each row leaves SHUT. Written AFTER the words of the 2 Gyr runs were read; no vote. -> margins.out"""
import zlib; from lib import *
sys.path.insert(0, os.path.join(ME, '..', 'TCL1_threshold_clock_in_clusters', 'blind'))
import tcl1b as T; from tcl1b import acc, XC, CL, FOOT, FLOOR, NDRAW
Klaw = nb.Klaw; src = open(os.path.join(ME, '..', 'TCL3B_blind_lumpy_cluster', 'score.py')).read(); exec(src[src.index('trim ='):src.index('ORDER =')])
OUT = open(os.path.join(ME, 'margins.out'), 'w')
def say(s): print(s); OUT.write(s + '\n')
u = np.linspace(-1, 2, 3001); nA = len(RALL)
for foot in A0:
    for tau in ('2', '0'):
        p = os.path.join(DATA, f's501_{foot}_{tau}_full.npz')
        if not os.path.exists(p): continue
        o = np.load(p)['o'][-41:]; f = G / (A0[foot] * 1e4); q = o[:, 2] * f / Klaw(o[:, 2 + nA] * f); k = np.log(q.mean()); n = o[:, 3 + 4 * nA].mean()
        say(f'{foot}, loss time {tau if tau != "0" else "none"}: k_run {k:.3f}, about {n:.0f} cold points in 100 kpc, counting error of one moment {1 / np.sqrt(n):.3f}; scatter in time {np.log(q).std():.3f}')
        for nm, kw in (('as read', {}), ('masses 20% lower', dict(mtot=.8)), ('stars twice', dict(mstar=2.)), ('common error 0.3', dict(common=.3)), ('one shared error', dict(shared=True))):
            e = u[np.argmax([stat(foot, y, **kw)[0] != 'SHUT' for y in u])]; say(f'    {nm:18s} SHUT ends at k_run {e:.3f}: {e - k:.3f} above the run')
say('TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled')
# TCL4B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
