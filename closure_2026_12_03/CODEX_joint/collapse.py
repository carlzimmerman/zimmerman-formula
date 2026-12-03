"""Conditioned two-field collapse. Usage: python3 -B collapse.py OUTPUT.json"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1]/'closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cosmic_fold/baryon_capture'
sys.path.insert(0, str(PARENT))
import check as parent
from check import native, L, G


def response(flux, slope, a0):
    # Independent quadratic form, permits signed flux.
    y = np.abs(flux)
    return np.sign(flux)*np.minimum(slope*y, np.sqrt(y*y/4 + a0*y) - y/2)


def aperture(shell, low, high):
    """Area mean of Delta Sigma per unit thin-shell mass."""
    def primitive(r):
        x = r/shell
        s = np.sqrt(np.maximum(1-x*x, 0.))
        return 2*(np.log1p(s)-s+np.log(np.maximum(x, 1.))) - (1-s)
    return (primitive(high)-primitive(low))/(np.pi*(high**2-low**2))


def build(folder):
    old = (PARENT/'partial/partial.cpp').read_text()
    before, after = old.split('int main(int argc,char **argv)')
    assert after.count('CaptureGravity grav') == after.count('double t=ti,target;') == 1
    after = after.replace('CaptureGravity grav', 'ContrastGravity grav')
    after = after.replace('double t=ti,target;', 'in >> grav.a_scale >> grav.slope; if(!in) return 5; double t=ti,target;')
    source = folder/'model.cpp'
    source.write_text(before+(HERE/'contrast.hpp').read_text()+'\nint main(int argc,char **argv)'+after)
    subprocess.run(['clang++','-O3','-std=c++17','-I',PARENT/'partial',source,'-o',folder/'model'], check=True)


def case(folder, foot, factor, grid):
    name = foot+'_wave_b3_z1'
    work = folder/f'{foot}_{factor}_{grid}'
    work.mkdir()
    cos, time, scale, _ = native.cosmology(foot)
    rho = 4*np.pi/3*cos.nbar0
    rb = 4*np.pi/3*cos.rhob0
    X = rho/rb
    slope = factor*X
    a0 = L.a0_of(foot)/L.TU**2
    ai = 1/11
    ti, tf = float(time(ai)), float(time(1/2.1))
    times = np.r_[ti, np.arange(ti+.1, tf-1e-7, .1), tf]
    n, h, soft, dt = {'base':parent.BASE, 'fine':parent.FINE, 'soft':parent.SOFT}[grid]
    xm = (native.MB/rho)**(1/3)
    q = np.linspace(0, 8*xm, n+1)
    step = 8*q[1]
    q = np.r_[q,np.arange(q[-1]+step,32*xm+.1*step,step)]
    table = np.genfromtxt(parent.TABLE/(name+'.csv'),delimiter=',',names=True)
    def col(key):
        return np.interp(q,table['q_kpc'],table[key])
    xc, xb = q*(1-col('delta_J')/3), q*(1-col('delta_b')/3)
    pc, pb = ai*col('vJ_kms')/L.TU, ai*col('vb_kms')/L.TU
    pc[0] = pb[0] = 0
    frac = .90
    n = len(q)
    with (work/'initial').open('w') as f:
        print(n,dt,h,soft,G,rho,rb/rho,2.,ti,cos.H0/L.TU,cos.Om,frac,file=f)
        np.savetxt(f,np.c_[q,xc,pc,xb,pb],fmt='%.17g')
        print(a0,slope,file=f)
    np.savetxt(work/'times',times,fmt='%.17g')
    subprocess.run([folder/'model',work/'initial',work/'times',work/'state'],check=True)
    state = np.memmap(work/'state',dtype=float,mode='r',shape=(len(times),3*n+2))
    assert np.isfinite(state).all() and np.all(np.diff(state[:,-2: ],axis=0)>=0)
    a = scale(tf)
    c, b = a*state[-1,:n], a*state[-1,n:2*n]
    captured = state[-1,2*n:3*n]>0
    compact = state[-1,-2]
    qf, xf, live = parent.free_elements(q,b,captured)
    assert np.isclose(compact+frac*rb*np.diff(qf**3)[live].sum(),frac*rb*q[-1]**3,rtol=1e-12)
    fold = native.edge(b)
    def masses(r):
        dark = native.enclosed(q,c,r,rho)
        bar = (1-frac)*native.enclosed(q,b,r,rb)
        bar += frac*rb*parent.free_charge(qf,xf,live,r)
        if r>=2.: bar += compact
        return bar, dark
    def read(r):
        bar, dark = masses(r)
        flux = G*(bar-dark/X)/r**2
        extra = response(flux,slope,a0)*r**2/G
        target = np.hypot(bar/2,r*np.sqrt(a0*bar/G))-bar/2
        return dict(kpc=r,baryons=bar,cold=dark,polarization=extra,
                    force_over_law=(bar+dark+extra)/(bar+target))
    radii = [10.,20.,30.]
    if fold: radii.extend([fold[0]/4,fold[0]/2,fold[0]])
    readings = [read(r) for r in radii]
    # Both species represented to this radius. Outside the aperture continue
    # the enclosed excess as constant, with a second truncation check.
    assert min(abs(b[-1]),abs(c[-1])) > 6000.
    bands = [(80.,130.),(500.,1100.),(1300.,2700.)]
    lenses = []
    for cutoff, bins in [(6000.,240),(6000.,480),(4500.,480)]:
        r = np.unique(np.r_[np.geomspace(60.,cutoff,bins),np.ravel(bands)])
        mb, md = np.asarray([masses(v) for v in r]).T
        newton = mb+md-(rb+rho)*(r/a)**3
        pol = r*r/G * response(G*(mb-md/X)/(r*r),slope,a0)
        shell = np.r_[1.,np.sqrt(r[1:]*r[:-1])]
        kernel = np.array([aperture(shell,*band) for band in bands])
        base = kernel @ np.diff(newton,prepend=0.) / 1e6
        lens = base + kernel @ np.diff(pol,prepend=0.) / 1e6
        lenses.append(dict(cutoff_kpc=cutoff,bins=bins,newton=base.tolist(),full=lens.tolist()))
    if factor==0 and foot=='canonical':
        ref=json.loads((PARENT/'partial/results.json').read_text())['cases']
        key='smaller_softening' if grid=='soft' else grid
        ref=ref[name+'_gas0.9_'+key]['epochs'][0]
        assert np.isclose(compact,ref['assembled_Msun'],rtol=1e-10)
        assert np.isclose(readings[-1]['force_over_law'],ref['baryon_fold']['force_ratio'],rtol=1e-9)
    print(work.name, compact, [round(v['force_over_law'],4) for v in readings], flush=True)
    return dict(foot=foot,factor=factor,grid=grid,slope=slope,compact=compact,
                baryon_fold_kpc=fold[0] if fold else None,readings=readings,lensing=lenses)


def main():
    assert np.isclose(aperture(1.,2.,4.),2*np.log(2)/(12*np.pi))
    assert aperture(8.,2.,4.) < 0
    assert response(0.,5.,1.)==0 and np.isclose(response(-.5,5.,1.),-.5)
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        build(folder)
        args = [(foot,k,g) for g in ['base','fine','soft']
                for foot in ['canonical','alt'] for k in [0,1,2]]
        with ThreadPoolExecutor(3) as pool:
            jobs=[pool.submit(case,folder,*entry) for entry in args]
            results=[job.result() for job in jobs]
    Path(sys.argv[1]).write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
