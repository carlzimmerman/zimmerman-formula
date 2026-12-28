"""Known answers for the two programs of LINE_SMOOTH.md in a round lump: the push against the clock's energy added up again after a thin shell is moved. python3 -W ignore known_smooth.py > known_smooth.out
Program one's formula is ../weigh.c's (kg = -x^2 u/(G m)) as it stands in a stored profile of the test row; program two's is its own class."""
import math, pathlib, re, subprocess, sys, tempfile
import numpy as np
H = pathlib.Path(__file__).resolve().parent; W = H.parents[6] / '_external_data' / 'one_pull_settled_weigh'
# program two: the class as second_smooth.py builds it
sys.argv = ['x', 'none']; ns = {'__name__': 'two', '__file__': str(H / 'second_smooth.py')}; exec(compile((H / 'second_smooth.py').read_text(), 'two', 'exec'), ns); Weigher, g_ = ns['Weigher'], ns['g_']
r = np.geomspace(3, 7000, 3000); mb = lambda x: 30 * x * x / (x + 8)**2; mc = lambda x: 700 * (np.log(1 + x / 60) - x / (60 + x)) / (math.log(1 + 500 / 60) - 500 / 560); m = mb(r) + mc(r); gb, gc = g_ * mb(r) / r**2, g_ * mc(r) / r**2; a0 = 9.3603e-11 * 3.0856776e19 / 1e6
for lo, hi in ((12.32, 12.72),):
    w = Weigher(r, a0, lo, hi, 1 / 3, 1); A = gb + .7 * gc; w.switch(m); k = w.push(m, 0 * r + 1, A, gc); print(f'(b) program two reads the mass inside: worst {np.abs(np.exp(w.read(m)) / m - 1).max():.1e}'); on = r[(np.abs(w.ds) > 0)]; print(f'    the step lies between {on.min():.0f} and {on.max():.0f} kpc in this lump')
    for x0 in on.min() * (on.max() / on.min())**np.array([.1, .3, .45, .7, .9]):
        x1 = x0 * 1.02; E = []; mu = 1e-4
        for y in (x0, x1): h = w.switch(m + mu * (r >= y)); E.append((w.energy(h, A, gc) * r**3).sum() * w.d / g_)
        n = np.flatnonzero((r >= x0) & (r < x1)); print(f'(c) program two, a shell moved from {x0:.0f} to {x1:.0f} kpc: extra pull from the energy added up again {(E[1] - E[0]) / mu / (r[n[-1] + 1] - r[n[0]]):+.4e}, from the program {k[n].mean():+.4e}')
# program one: its own C functions on the same lump, called through a small main
c = (H.parent / 'weigh.c').read_text(); i = c.index('int main('); main = '''int main(void){PI=acos(-1);H0=.674*.1022712;a0=9.3603e-11/(3.0857e19/pow(3.15576e16,2));lo=12.32;hi=12.72;whole=1;mixd=1;fb=1;vol=0;nb=300;nc=400;static double q1[N];for(int i=0;i<nb;i++){double x=3*pow(7000./3,i/(nb-1.));R[i]=x;mb[i]=1e10*(30*x*x/((x+8)*(x+8)));}
ncold=6000;cr[0]=0;cm[0]=0;for(int i=1;i<=ncold;i++){double x=3*pow(8000./3,(i-1)/(ncold-1.));cr[i]=x;cm[i]=1e10*700*(log(1+x/60)-x/(60+x))/(log(1+500/60.)-500/560.);}
for(int i=0;i<nc;i++){double x=3*pow(7000./3,i/(nc-1.));r[i]=x;double c_=1e10*700*(log(1+x/60)-x/(60+x))/(log(1+500/60.)-500/560.);gb[i]=G*1e10*(30*x*x/((x+8)*(x+8)))/(x*x);gc[i]=G*c_/(x*x);A[i]=gb[i]+.7*gc[i];Q[i]=1;}weigh();
for(int i=0;i<NG;i++)if(kg[i]!=0)printf("%.6g %.6g %.6g\\n",xg[i],kg[i],sg[i]);return 0;}'''
with tempfile.TemporaryDirectory() as T:
    p = pathlib.Path(T); (p / 'a.c').write_text(c[:i] + main); subprocess.run(['cc', '-O2', '-o', str(p / 'a'), str(p / 'a.c'), '-lm'], check=True); o = np.array([[float(v) for v in l.split()] for l in subprocess.run([str(p / 'a')], capture_output=True, text=True).stdout.split('\n') if l])
u = 1.022712**2; k1 = np.interp(o[:, 0], r, k) * u; f = np.abs(k1) > .02 * np.abs(k1).max(); print(f'(c) program one against program two, the same lump, {f.sum()} places where the push counts: ratio {np.median(o[f, 1] / k1[f]):.4f}, worst {np.abs(o[f, 1] / k1[f] - 1).max():.3f}; greatest push {np.abs(o[:, 1]).max():.1f} kpc per billion years squared at {o[np.argmax(np.abs(o[:, 1])), 0]:.0f} kpc, where the ordinary pull of all matter is {np.interp(o[np.argmax(np.abs(o[:, 1])), 0], r, (gb + gc)) * u:.1f}')
