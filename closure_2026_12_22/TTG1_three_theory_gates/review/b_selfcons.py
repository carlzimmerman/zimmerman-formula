#!/usr/bin/env python3
"""b_selfcons.py -- reviewer B, PART 2.  The lane's linear recipe takes the law's slope at NEWTON's pull of ordinary matter (ttg1_lib.web, ttg1_cmb.table, ttg1_lens.extra).
In the action the slope is taken at grad phi, and lap phi = 4piG rho_b + (T/4) eta: the range term weakens that pull.  Here: the same linear equations with the web's pull
(a) Newton's, as the lane has it, (b) grad phi, found together with the field at every step.  Same standard numbers (CSA1 L6P), same mean slope WM at the rms, or the Gaussian average of the slope.
Writes b_selfcons.npz (lensing ratio per L) to the reviewer's temporary folder and prints a table."""
import os, sys, json, math, numpy as np, camb
from camb import model
TMP='/private/tmp/claude-501/s/962609819237/scratchpad/revB'
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../..'))
p=json.load(open(os.path.join(R,'closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts/fit_L6P.json')))['pars']
c=2.99792458e8; Mpc=3.0856775814913673e22
A0={'canonical':9.3603e-11,'alt':1.1312e-10}; XI={('canonical',8):1.29e4,('alt',8):1.17e4,('canonical',10):1.05e4,('alt',10):9.5e3}
h=p['h']; ob,oc=p['ob']/h**2,p['oc']/h**2; om=ob+oc; orad=4.18e-5/h**2; ol=1-om-orad; H0=h*1e5/Mpc
WL=lambda y:np.sqrt(0.25+1/y)-0.5
WM=lambda y:WL(y)-1/y/(6*np.sqrt(0.25+1/y))
u=np.linspace(1e-4,9,3000); mw=u**2*np.exp(-u**2/2); sg=np.logspace(-8,3,400); Wg=np.array([np.sum(mw*WM(s*u/np.sqrt(3)))/np.sum(mw) for s in sg])
Wgauss=lambda y:math.exp(np.interp(math.log(y),np.log(sg),np.log(Wg)))
cp=camb.CAMBparams(); cp.set_cosmology(H0=100*h,ombh2=p['ob'],omch2=p['oc'],tau=p['tau'],mnu=0.,num_massive_neutrinos=0,nnu=3.046,TCMB=2.7255); cp.InitPower.set_params(As=math.exp(p['lnA'])*1e-10,ns=p['ns'])
zi=60.; cp.set_matter_power(redshifts=[zi*1.02,zi,zi/1.02,0.],kmax=60.); cp.NonLinear=model.NonLinear_none
res=camb.get_results(cp); tr=res.get_matter_transfer_data(); kk=tr.transfer_data[0,:,0]*h; zz=np.array(res.transfer_redshifts); ix=[int(np.argmin(abs(zz-q))) for q in (zi*1.02,zi,zi/1.02)]
k=np.geomspace(1e-4,45,150); lk=np.log(k); g_=lambda v:np.interp(lk,np.log(kk),v); tb=[g_(tr.transfer_data[2,:,i]*kk**2) for i in ix]; tc=[g_(tr.transfer_data[1,:,i]*kk**2) for i in ix]
dl=math.log((1+zi*1.02)/(1+zi/1.02)); Prim=2*np.pi**2/k**3*math.exp(p['lnA'])*1e-10*(k/0.05)**(p['ns']-1); wk=np.gradient(k)
E2=lambda a:orad/a**4+om/a**3+ol
def solve(foot,n=8,w=1.0,mode='self',avg='rms',nst=260):
    xs=np.linspace(-math.log(1+zi),0,nst+1); dx=xs[1]-xs[0]; y=np.array([tb[1],(tb[2]-tb[0])/dl,tc[1],(tc[2]-tc[0])/dl]); S=[];Lg=[];info=[]
    last=[10.]
    def W_(db,a):
        if foot is None: return 0.,0.,0.
        mm=a*a*0.5*XI[foot,n]*(3*67400/c)**2*(h/0.674*math.sqrt(E2(a)))**n; ff=Wgauss if avg=='gauss' else lambda q:float(WM(q)); W=last[0]
        for _ in range(60):
            g2=np.sum(wk*db**2*Prim/(2*np.pi**2)/((1+mm*W/k**2)**2 if mode=='self' else 1.)); s=w*1.5*H0**2*ob/a**2*Mpc*math.sqrt(g2)/A0[foot]; Wn=ff(s)
            if abs(Wn/W-1)<1e-5: break
            W=math.sqrt(W*Wn)
        last[0]=W; return W,mm,s
    def rhs(x,y,Wm):
        a=math.exp(x); W,mm=Wm; e=1.5/a**3/E2(a); src=e*(ob*y[0]+oc*y[2]); fr=2+0.5*(-4*orad/a**4-3*om/a**3)/E2(a)
        return np.array([y[1],src+e*ob*y[0]*W/(1+mm*W/k**2)-fr*y[1],y[3],src-fr*y[3]])
    for i,x in enumerate(xs):
        a=math.exp(x); W,mm,s=W_(y[0],a); t=(ob*y[0]+oc*y[2])/om; S.append(t); Lg.append(t+ob/om*y[0]*W/(1+mm*W/k**2)); info.append((a,W,mm,s))
        if i==nst: break
        k1=rhs(x,y,(W,mm)); W2,m2,_=W_((y+dx/2*k1)[0],math.exp(x+dx/2)); k2=rhs(x+dx/2,y+dx/2*k1,(W2,m2)); k3=rhs(x+dx/2,y+dx/2*k2,(W2,m2)); W3,m3,_=W_((y+dx*k3)[0],math.exp(x+dx)); k4=rhs(x+dx,y+dx*k3,(W3,m3)); y=y+dx/6*(k1+2*k2+2*k3+k4)
    return np.array(S),np.array(Lg),np.array(info)
chis=res.conformal_time(0)-res.tau_maxvis; Ls=np.unique(np.round(np.geomspace(2,8000,70)).astype(int))
def clpp(T,info):
    a=info[:,0]; z=1/a-1; chi=res.comoving_radial_distance(np.maximum(z,0)); o=np.argsort(chi); o=o[(chi[o]>1)]; fine=np.linspace(5,chi[o][-1],1500); jj=np.interp(fine,chi[o],np.arange(len(o))); out=[]
    lnT=np.log(np.abs(T[o])); zf=np.interp(fine,chi[o],z[o])
    for L in Ls:
        kq=(L+.5)/fine; ok=(kq<k[-1])&(kq>k[0]); ki=np.interp(np.log(kq),lk,np.arange(len(k))); i0=np.clip(jj.astype(int),0,len(o)-2); u0=jj-i0; m0=np.clip(ki.astype(int),0,len(k)-2); v0=ki-m0
        val=(1-u0)*((1-v0)*lnT[i0,m0]+v0*lnT[i0,m0+1])+u0*((1-v0)*lnT[i0+1,m0]+v0*lnT[i0+1,m0+1]); De=np.exp(2*val); pr=np.exp(np.interp(np.log(kq),lk,np.log(Prim)))
        out.append(np.sum(np.where(ok,((chis-fine)/(chis*fine))**2/fine**2*((1+zf)/kq**2)**2*De*pr,0)))
    return np.array(out)
if __name__=='__main__':
    S0,_,I0=solve(None); c0=clpp(S0,I0); out={'L':Ls}
    for foot in A0:
        for tag,kw in (('newton_w1',dict(mode='newton')),('self_w1',{}),('self_w0.3333',dict(w=1/3)),('self_w3',dict(w=3.)),('self_n10',dict(n=10)),('selfgauss_w1',dict(avg='gauss')),('newton_w0.3333',dict(mode='newton',w=1/3))):
            S,Lg,I=solve(foot,**kw); r=clpp(Lg,I)/c0; out[f'{foot}_{tag}']=r
            q=[]
            for zq in (0,0.5,1.0):
                j=int(np.argmin(abs(1/I[:,0]-1-zq))); q.append(f'z{zq}: pull {I[j,3]:.2e} a0, slope {I[j,1]:.1f}, light power at k .1/.2/.3 '+'/'.join(f'{float(np.interp(math.log(x),lk,(Lg[j]/S0[j])**2)):.2f}' for x in (.1,.2,.3)))
            print(f'{foot:9s} {tag:15s} C_L ratio at 30/100/200/400/800/1500: '+' / '.join(f'{np.interp(math.log(x),np.log(Ls),r):.3f}' for x in (30,100,200,400,800,1500))+' | '+'; '.join(q)+f' | matter k .2 z 0 {100*(np.interp(math.log(.2),lk,S[-1]/S0[-1])-1):+.2f}%',flush=True)
    np.savez(os.path.join(TMP,'b_selfcons.npz'),**out)
