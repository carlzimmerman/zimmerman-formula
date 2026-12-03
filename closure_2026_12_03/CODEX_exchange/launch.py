"""Prepare cosmological initial data and run the spherical shell solver."""
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PARENT = ROOT/'closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cosmic_fold/baryon_capture'
sys.path.insert(0, str(PARENT))
from check import native, free_elements, free_charge, TABLE, L, G

# baryon intervals inside 8 xm, mesh, gravity softening, timestep, inner cold count
GRIDS = dict(pilot=(1000,2.,2.,.002,2048),base=(2800,1.,2.,.001,8192),
             fine=(5600,.5,2.,.0005,16384),soft=(5600,.5,1.,.0005,16384))


def build(work):
    src=(PARENT/'partial/partial.cpp').read_text()
    head, _ = src.split('int main(int argc,char **argv)')
    (work/'capture_helpers.hpp').write_text(head)
    subprocess.run(['clang++','-O3','-std=c++17','-I',work,'-I',PARENT/'partial',
                    HERE/'evolve.cpp','-o',work/'evolve'],check=True)


def launch(work, profile, grid, epochs, amp=1., field=1., sigma=0., cell=2.,
           seed=51, fraction=.9, kappa=.5):
    foot=profile.split('_')[0]
    cos, time, _, _=native.cosmology(foot)
    a0=L.a0_of(foot)*2*kappa/L.TU**2
    ai=1/11
    rho=4*np.pi/3*cos.nbar0
    rb=4*np.pi/3*cos.rhob0
    n,h,eps,dt,nc=GRIDS[grid]
    xm=(native.MB/rho)**(1/3)
    q=np.linspace(0,8*xm,n+1)
    dq=8*q[1]
    q=np.r_[q,np.arange(q[-1]+dq,32*xm+.1*dq,dq)]
    edge=np.r_[2000*np.cbrt(np.arange(nc+1)/nc),
               np.linspace(2000,5000,nc//4+1)[1:],
               np.linspace(5000,q[-1],nc//4+1)[1:]]
    centers=np.cbrt((edge[:-1]**3+edge[1:]**3)*.5)
    table=np.genfromtxt(TABLE/(profile+'.csv'),names=True,delimiter=',')
    def species(labels,delta,v):
        position=labels*(1-amp*np.interp(labels,table['q_kpc'], table[delta])/3)
        speed=ai*amp*np.interp(labels,table['q_kpc'],table[v])/L.TU
        speed[labels==0]=0
        return position,speed
    xb,pb=species(q,'delta_b','vb_kms')
    xc,pc=species(centers,'delta_J','vJ_kms')
    assert np.all(np.diff(xc)>0) and np.all(np.diff(xb)>0)
    with tempfile.TemporaryDirectory(dir=work) as folder:
        tmp=Path(folder)
        with (tmp/'input').open('w') as out:
            print(len(q),len(centers),dt,h,eps,G,rho,rb/rho,time(ai),
                  cos.H0/L.TU,cos.Om,fraction,a0,field,sigma,cell,seed,file=out)
            np.savetxt(out,np.column_stack([q,xb,pb]),fmt='%.17g')
            np.savetxt(out,np.column_stack([edge[:-1],edge[1:],centers,xc,pc]),fmt='%.17g')
        times=time(1/(1+np.asarray(epochs)))
        assert np.all(np.diff(times)>0)
        np.savetxt(tmp/'times',times,fmt='%.17g')
        subprocess.run([work/'evolve',tmp/'input',tmp/'times',tmp/'state'],check=True)
        with (tmp/'state').open('rb') as f:
            for z in epochs:
                a=1/(1+z)
                b=np.fromfile(f,count=len(q))*a
                cap=np.fromfile(f,count=len(q))>0
                c=np.fromfile(f,count=5*len(centers)).reshape(-1,5)
                c[:,0]*=a
                H=cos.H0/L.TU*np.sqrt(cos.Om/a**3+1-cos.Om)
                c[:,1]=c[:,1]/a+H*c[:,0]
                compact,energy,nd=np.fromfile(f,count=3)
                diag=np.fromfile(f,count=int(nd))
                yield dict(z=z,q=q,b=b,cap=cap,compact=compact,energy=energy,c=c,
                           edge=edge,centers=centers,diag=diag,rb=rb,rho=rho,
                           a0=a0,fraction=fraction,field=field)
            assert not f.read()
