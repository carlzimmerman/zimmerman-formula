#!/usr/bin/env python3
"""b_lens1.py -- reviewer B, PART 1 (blind).  Own estimate of the change of the CMB lensing power.
Own derivation (weak field, quasi-static, from the action in FROZEN_CRITERIA section 1):
  Psi = Phi = U + eta;  lap U = 4piG rho_all;  lap phi = 4piG rho_b + m2 eta;  lap eta = div[ W(|grad phi|/a0) grad phi ]
  m2 = xi K0^2 (K/K0)^n / 2,  K = 3H/c (trace; my reading of the letter K0)
  linear step:  phi_k = -4piG a^2 rho_b d_b / (k^2 + a^2 m2 W),  eta_k = W phi_k
  ordinary matter: feels U+eta; cold: feels U.   Light: U+eta.
Web's pull: |grad phi| rms from its own spectrum, W = Gaussian regression slope <W_s g^2>/<g^2>; found together at every step."""
import numpy as np, json, sys
import camb
from camb import model
c=2.99792458e8; Mpc=3.0856775814913673e22; G=6.6743e-11
FOOT={'canonical':dict(a0=9.3603e-11,xi=1.29e4),'alt':dict(a0=1.1312e-10,xi=1.17e4)}
n_pow=8
pars=dict(ombh2=0.022357,omch2=0.120942,H0=67.408,As=np.exp(3.0752)*1e-10,ns=0.96707,tau=0.0697)
def Ws(y): return -0.5+np.sqrt(0.25+1.0/np.maximum(y,1e-30))
# Gaussian regression slope table versus s = g_rms/a0
u=np.linspace(1e-4,9,4000); mw=u**2*np.exp(-u**2/2); 
sgrid=np.logspace(-8,3,500)
Wreg=np.array([np.sum(mw*u**2*Ws(s*u/np.sqrt(3)))/np.sum(mw*u**2) for s in sgrid])
def Weff(s): return np.exp(np.interp(np.log(s),np.log(sgrid),np.log(Wreg)))
cp=camb.set_params(ombh2=pars['ombh2'],omch2=pars['omch2'],H0=pars['H0'],As=pars['As'],ns=pars['ns'],tau=pars['tau'],nnu=3.046,mnu=0.0,num_massive_neutrinos=0)
zi=100.0
cp.set_matter_power(redshifts=[zi*1.02,zi,zi*0.98,0.0],kmax=60.0)
cp.NonLinear=model.NonLinear_none
res=camb.get_results(cp); tr=res.get_matter_transfer_data()
kh=tr.transfer_data[0,:,0]; h=pars['H0']/100; kk=kh*h
zs=np.array(res.transfer_redshifts); 
def T(name,z):
    i=int(np.argmin(abs(zs-z))); idx={'c':model.Transfer_cdm,'b':model.Transfer_b}[name]
    return tr.transfer_data[idx-1,:,i]*kk**2   # delta per unit curvature
k=np.logspace(-4,np.log10(45),260)
lk=np.log(k); f=lambda v:np.interp(lk,np.log(kk),v)
db0,dc0=f(T('b',zi)),f(T('c',zi))
def dd(name): # d delta / d ln a
    zp,zm=zi*1.02,zi*0.98; return (f(T(name,zm))-f(T(name,zp)))/(np.log((1+zp)/(1+zm)))
vb0,vc0=dd('b'),dd('c')
Prim=2*np.pi**2/k**3*pars['As']*(k/0.05)**(pars['ns']-1)
H0=pars['H0']*1e3/Mpc; ob,oc=pars['ombh2']/h**2,pars['omch2']/h**2; om=ob+oc
orad=2.472e-5*(1+0.2271*3.046)/h**2; ol=1-om-orad
E2=lambda a: orad/a**4+om/a**3+ol
def dlnH(a): return 0.5*(-4*orad/a**4-3*om/a**3)/E2(a)
def m2a2(a,xi,n): # comoving, per Mpc^2
    return a*a*xi*9*(H0/c*Mpc)**2*E2(a)**(n/2)/2
def gfac(a): return 4*np.pi*G*0+1.5*H0**2*ob/a**2*Mpc   # physical pull per (delta_b/k[1/Mpc]) : 4piG rho_b a
wk=np.gradient(k)
def webW(db,a,fo,n,scale,extra=None,range_on=True):
    a0=fo['a0']; mm=m2a2(a,fo['xi'],n) if range_on else 0.0
    W=10.0
    P=db**2*Prim if extra is None else db**2*Prim*extra
    for it in range(200):
        g2=np.sum(wk*P/(2*np.pi**2)/(1+mm*W/k**2)**2)*gfac(a)**2
        Wn=Weff(np.sqrt(g2)*scale/a0)
        if abs(Wn-W)<1e-6*W: break
        W=np.sqrt(W*Wn)
    return W,np.sqrt(g2)/a0,mm
def run(foot=None,n=n_pow,scale=1.0,range_on=True,nst=1500,zout=None):
    x0,x1=np.log(1/(1+zi)),0.0; xs=np.linspace(x0,x1,nst+1); dx=xs[1]-xs[0]
    y=np.array([db0,vb0,dc0,vc0]); hist=[]
    fo=FOOT[foot] if foot else None
    def rhs(x,y):
        a=np.exp(x); db,vb,dc,vc=y
        src=1.5*(ob*db+oc*dc)/a**3/E2(a)
        ex=0.0
        if fo is not None:
            W,g,mm=webW(db,a,fo,n,scale,range_on=range_on)
            ex=1.5*ob*db/a**3/E2(a)*W/(1+mm*W/k**2)
        fr=2+dlnH(a)
        return np.array([vb,src+ex-fr*vb,vc,src-fr*vc])
    for i,x in enumerate(xs):
        a=np.exp(x); 
        if fo is not None: W,g,mm=webW(y[0],a,fo,n,scale,range_on=range_on)
        else: W=g=mm=0.0
        S=(ob*y[0]+oc*y[2])/om*1.0; Leff=S+(ob/om)*y[0]*W/(1+mm*W/k**2)
        hist.append((a,W,g,mm,S,Leff,y[0].copy()))
        if i==nst: break
        k1=rhs(x,y);k2=rhs(x+dx/2,y+dx/2*k1);k3=rhs(x+dx/2,y+dx/2*k2);k4=rhs(x+dx,y+dx*k3)
        y=y+dx/6*(k1+2*k2+2*k3+k4)
    return hist
bg=res
chis=res.conformal_time(0)-res.tau_maxvis
def clpp(hist,Ls,key=5):
    aa=np.array([q[0] for q in hist]); z=1/aa-1; sel=z<60
    z=z[sel]; chi=res.comoving_radial_distance(z); o=np.argsort(chi); 
    arr=np.array([q[key] for q in hist])[sel]
    out=[]
    for L in Ls:
        val=[]
        for j in o:
            ch=chi[j]
            if ch<20: val.append(0.0); continue
            kq=(L+0.5)/ch
            if kq>k[-1] or kq<k[0]: val.append(0.0); continue
            De=np.interp(np.log(kq),lk,arr[j]); Pr=np.interp(np.log(kq),lk,np.log(Prim)); 
            PW=(1.5*om*(H0/c*Mpc)**2*(1+z[j])/kq**2)**2*De**2*np.exp(Pr)
            val.append(4*((chis-ch)/(chis*ch))**2*PW/ch**2)
        out.append(np.trapz(val,chi[o]))
    return np.array(out)
if __name__=='__main__':
    Ls=np.array([8,20,40,60,100,150,200,300,400,600,800,1000,1500,2000,3000])
    std=run(None); c0=clpp(std,Ls)
    # known answer: Limber against CAMB linear lensing
    cam=res.get_lens_potential_cls(lmax=3100,raw_cl=True)[:,0]
    print('KNOWN ANSWER: my linear lensing power / CAMB linear, L:',[ (int(L),round(float(a/cam[L]),4)) for L,a in zip(Ls,c0)])
    print('sigma check: standard growth total matter z=0 over CAMB at k 0.05,0.2:',[round(float(np.interp(np.log(q),lk,std[-1][4])/np.interp(np.log(q),np.log(kk),tr.transfer_data[model.Transfer_tot-1,:,int(np.argmin(abs(zs)))]*kk**2)),4) for q in (0.05,0.2)])
    out={}
    for foot in FOOT:
        for tag,kw in (('central',{}),('web pull x3',dict(scale=3.)),('web pull /3',dict(scale=1/3.)),('n=10',dict(n=10)),('no range term',dict(range_on=False))):
            hh=run(foot,**kw); cl=clpp(hh,Ls)
            r=cl/c0; rg=clpp(hh,Ls,key=4)/c0
            out[f'{foot} {tag}']=dict(L=Ls.tolist(),ratio=r.tolist(),growth_only=rg.tolist())
            zz=[0,0.25,0.5,1,2,3]
            aa=np.array([q[0] for q in hh]); s=[]
            for z in zz:
                j=int(np.argmin(abs(1/aa-1-z))); q=hh[j]; st=std[j]
                kc=np.sqrt(q[3]*q[1]); 
                li=[np.interp(np.log(kq),lk,q[5]/q[4])-1 for kq in (0.05,0.1,0.2)]
                s.append(f'z{z}: W {q[1]:.1f} g/a0 {q[2]:.2e} kcut {kc:.3f} light+ {100*li[0]:.1f}/{100*li[1]:.1f}/{100*li[2]:.1f}% dm(k.05,.2) {100*(np.interp(np.log(.05),lk,q[4]/st[4])-1):.2f}/{100*(np.interp(np.log(.2),lk,q[4]/st[4])-1):.2f}%')
            print(f'\n{foot} {tag}: C_L ratio '+' '.join(f'{L}:{x:.4f}' for L,x in zip(Ls,r)))
            print('   matter growth part alone '+' '.join(f'{L}:{x:.4f}' for L,x in zip(Ls,rg)))
            for q in s: print('   ',q)
    json.dump(out,open(sys.argv[1] if len(sys.argv)>1 else 'b_lens1.json','w'),indent=1)
