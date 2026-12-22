# OMW1 blind repeat: own library. Rules: given/FROZEN_CRITERIA.md + AMENDMENT_A1.md
import json,sys,math,os
import numpy as np
from scipy.optimize import least_squares,minimize
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as chi2d
G0='given/'
WK='work/'
sys.path.insert(0,G0)
import raw1_model as m
GN,MS,K=6.674e-11,1.989e30,3.0857e19
A0={'canonical':9.36e-11,'alt':1.13e-10}
FT=('canonical','alt')
SS={'B1_s-':0.8950276243093923,'B1_s-/2':0.9475138121546961,'B1_s1':1.,'B1_s+/2':1.0524861878453038,'B1_s+':1.1049723756906078}
def law(gN,a): return .5*(gN+np.sqrt(gN*gN+4*a*gN))
# ---- round ordinary matter
RT=np.logspace(math.log10(3),math.log10(450),420)
_c=WK+'mparts.npz'
if os.path.exists(_c): MT=np.load(_c)['MT']
else:
    MT=np.array([m.M_parts(x) for x in RT]); np.savez(_c,MT=MT)
def Mb(r):
    lr=np.log(r); return np.interp(lr,np.log(RT),MT[:,0]),np.interp(lr,np.log(RT),MT[:,1])
# ---- sealed plane tables -> ordinary matter's plane V^2 (stars per s, gas), as the task tells it
_t=json.load(open(G0+'mwk1_tables_simple.json'))['sealed']; PR=np.array(_t['grids']['P2_R'])
def tab(ft,rd,k): return np.array(_t['predictions'][ft][rd][k]['P2']['Vc'])
sg=np.array(list(SS.values()))
WT={}; PDc={}
_M=np.array([m.M_parts(x) for x in PR])
for f in FT:
    w=[]
    for k,s in SS.items():
        gN=GN*(s*_M[:,0]+_M[:,1])/(PR*K)**2
        w.append(tab(f,'RMv',k)**2-(law(gN,A0[f])-gN)*PR*K/1e6)
    WT[f]=np.polyfit(sg,np.array(w),1)            # [stars],[gas] km2/s2
    PDc[f]=np.polyfit(sg,np.array([tab(f,'PD',k)**2 for k in SS]),2)
_d=np.load(WK+'direct_disc.npz')
DIR=np.array([_d['stars'],_d['gas']])             # own direct disc calculation (check, not the headline)
# ---- Rule 6 ratio
_f=json.load(open(G0+'fhs1_field.json')); FR=np.array(_f['r_kpc'])
FG={k:np.array(v) for k,v in _f['g'].items()}
def rule6(r,f): return np.interp(np.log(r),np.log(FR),FG['B_'+f]/FG['law_'+f],left=1.)
# ---- data
_r=json.load(open(G0+'mgr1_rings.json')); R1=np.array(_r['R']);V1=np.array(_r['V']);C1=np.array(_r['C']);CE=np.array(_r['ceph'])
RD=np.concatenate([R1,[20.,20.]])
RH=np.array([32.4,30.,50.,80.,50.,50.,90.,221.6])   # H1,H2a,b,c,H3,H4,H6,H7
def vM(M,r): return math.sqrt(GN*M*MS/(r*K))/1e3
L10=math.log(10)
LH=np.log([vM(2.85e11,32.4),vM(10**11.4095,30),vM(10**11.6537,50),vM(10**11.8032,80),169.5,vM(4.59e11,50),151.,vM(12.4e11,221.6)])
EH=np.array([.5*.10/2.85,.5*L10*.0261,.5*L10*.0390,.5*L10*.0565,3/169.5,0,14/151.,.5*1.6/12.4])
H4p,H4m=.5*.48/4.59,.5*.37/4.59
C2=np.array([[1,.05,.19],[.05,1,.47],[.19,.47,1]])
RG=np.exp(np.linspace(math.log(15),math.log(100),24))
RALL=np.concatenate([RD,RH,RG]); nD,nH=19,8
DN=['D1','D2','D3','H1','H2','H3','H4','H5','H6','H7']; NN=dict(D1=17,D2=1,D3=1,H1=1,H2=3,H3=1,H4=1,H5=3,H6=1,H7=1)
# ---- Sagittarius map: own Gaussian process on ln(chi2+1)
_s=json.load(open(G0+'omw1_sag.json')); SU=np.array(_s['U']);SC=np.log(np.array(_s['chi2'])+1); SP=np.array(_s['P'])
_mu=SU.mean(0);_sd=SU.std(0)
def _poly(U):
    z=(U-_mu)/_sd; c=[np.ones(len(z))]+[z[:,i] for i in range(3)]+[z[:,i]*z[:,j] for i in range(3) for j in range(i,3)]
    return np.array(c).T
def _kern(A,B,l):
    d=((A[:,None,:]-B[None,:,:])/l)**2; return np.exp(-.5*d.sum(2))
def gpfit():
    F=_poly(SU); b0=np.linalg.lstsq(F,SC,rcond=None)[0]; y=SC-F@b0
    def nll(p):
        l=np.exp(p[:3]);Kq=np.exp(2*p[3])*_kern(SU,SU,l)+np.exp(2*p[4])*np.eye(len(y))
        try: L=np.linalg.cholesky(Kq)
        except Exception: return 1e9
        a=np.linalg.solve(L,y); return .5*a@a+np.log(np.diag(L)).sum()
    best=None
    for st in ([-2,-2,-2,-1,-2.5],[-1,-1,-1,-.5,-2]):
        o=minimize(nll,st,method='Nelder-Mead',options=dict(maxiter=1200,xatol=1e-2,fatol=1e-2))
        if best is None or o.fun<best.fun: best=o
    p=best.x;l=np.exp(p[:3]);Kq=np.exp(2*p[3])*_kern(SU,SU,l)+np.exp(2*p[4])*np.eye(len(y));Ki=np.linalg.inv(Kq);al=Ki@y
    loo=al/np.diag(Ki)
    return dict(b0=b0,l=l,al=al,sf2=np.exp(2*p[3]),loo=loo,rms=float(np.sqrt((loo**2).mean())),p=p)
_g=WK+'gp.npz'
if os.path.exists(_g): GP={k:v for k,v in np.load(_g).items()}
else:
    GP=gpfit(); np.savez(_g,**GP)
def sagU(U):
    U=np.atleast_2d(U); y=_poly(U)@GP['b0']+GP['sf2']*_kern(U,SU,GP['l'])@GP['al']
    return max(float(np.exp(y[0])-1),0.)
# nearest TF curve: lnV = c + al * h_rs(r), h=.5*(ln rs - .5 ln(rs2+r2)), 0<=al<=1
LRS=np.linspace(math.log(2.),math.log(100.),80); _RS=np.exp(LRS)
def hrs(rs,r): return .5*(np.log(rs)-.5*np.log(rs*rs+r*r))
_HG=np.array([hrs(x,RG) for x in _RS]);_HM=_HG.mean(1);_HC=_HG-_HM[:,None];_HS=(_HC**2).sum(1)
R3=np.array([20.,45.,100.])
def nearTF(lv):
    ym=lv.mean();y=lv-ym; al=np.clip(_HC@y/_HS,0,1); sse=((y-al[:,None]*_HC)**2).sum(1); i=int(np.argmin(sse)); lr=LRS[i]
    if 0<i<len(LRS)-1:
        a,b,c=sse[i-1],sse[i],sse[i+1]; den=a-2*b+c
        if den>1e-30: lr+=np.clip(.5*(a-c)/den,-.5,.5)*(LRS[1]-LRS[0])
    rs=math.exp(lr);h=hrs(rs,RG);hc=h-h.mean();a1=min(max(float(hc@y/(hc@hc)),0),1)
    return ym-a1*h.mean()+a1*hrs(rs,R3),(rs,a1,math.sqrt(((y-a1*hc)**2).mean()))
def sag_of_curve(lv): return sagU(nearTF(lv)[0])
# ---- models. each returns V in the plane (19), ln V halo (8), ln V on RG
_Ms,_Mg=Mb(RALL); _x=1e-6*GN/(RALL*K)
NS,NG=_Ms*_x,_Mg*_x                                  # round Newtonian V^2, km2/s2
R6={f:rule6(RALL,f) for f in FT}
_cache={}
def _pe(f,wk):
    if (f,wk) not in _cache:
        W={'told':WT[f],'direct':DIR}[wk]
        _cache[(f,wk)]=(CubicSpline(PR,W[0])(RD)-NS[:nD],CubicSpline(PR,W[1])(RD)-NG[:nD])
    return _cache[(f,wk)]
_pd={}
def pdV2(s,f):
    if f not in _pd: _pd[f]=np.array([CubicSpline(PR,PDc[f][i])(RD) for i in range(3)])
    c=_pd[f]; return c[0]*s*s+c[1]*s+c[2]
def formB(f,s=1.,a0=1.,e=0.,rend=None,mgas=0.,gasd=0.,A=1.,b=0.,reading='RMv',wk='told',r6=True):
    r=RALL; vn=s*NS+(1+gasd)*NG
    if mgas: vn=vn+1e-6*GN*mgas*1e11*MS*np.minimum(r/250.,1)**1.5/(r*K)
    a=A0[f]*a0; conv=1e6/(r*K); gN=vn*conv
    def tot(gN,rat):
        if e:
            ae=abs(e)*a; g=law(gN+ae*ae/(a+ae),a)-ae     # one-dimensional formula, simple law
            if e<0: g=2*law(gN,a)-g                      # mirrored, only so that averages in K4 are not cut at 0
        else: g=law(gN,a)
        return g*rat
    v2=tot(gN,R6[f] if r6 else 1.)/conv
    if rend is not None:
        q=np.array([rend]);ms,mg=Mb(q); vq=(s*ms+(1+gasd)*mg)*1e-6*GN/(q*K)
        if mgas: vq=vq+1e-6*GN*mgas*1e11*MS*min(rend/250.,1)**1.5/(q*K)
        gq=vq*1e6/(q*K); cq=float(((tot(gq,rule6(q,f) if r6 else 1.)-gq)*q*K/1e6)[0])   # cloud V^2 at r_end
        v2=np.where(r>rend,vn+cq*rend/r,v2)
    if reading=='PD': vp=pdV2(s,f)
    else:
        x,y=_pe(f,wk); ex=s*x+(1+gasd)*y; vp=v2[:nD]+ex
    lv=.5*np.log(np.maximum(v2,1.)); sh=math.log(A)+b*np.log(r/30.)
    return np.sqrt(np.maximum(vp,1.))*np.exp(sh[:nD]),lv[nD:nD+nH]+sh[nD:nD+nH],lv[nD+nH:]+sh[nD+nH:]
def nfw(f,s,lM,lc,A=1.,b=0.,wk='told'):
    r=RALL; h=.7; rhoc=3*(100*h*1e3/(1e3*K))**2/(8*math.pi*GN); M=10**lM*MS;c=10**lc
    r200=(3*M/(800*math.pi*rhoc))**(1/3)/K; x=r/r200*c; mu=lambda t:np.log1p(t)-t/(1+t)
    v2=s*NS+NG+1e-6*GN*M*mu(x)/mu(c)/(r*K); x_,y_=_pe(f,wk); vp=v2[:nD]+s*x_+y_
    lv=.5*np.log(v2); sh=math.log(A)+b*np.log(r/30.)
    return np.sqrt(vp)*np.exp(sh[:nD]),lv[nD:nD+nH]+sh[nD:nD+nH],lv[nD+nH:]+sh[nD+nH:]
FK=np.log([10.,20.,35.,60.,100.,220.])
def free(p,f='canonical',wk='told'):
    cs=CubicSpline(FK,np.asarray(p),bc_type='natural'); lr=np.log(RALL); y=cs(lr)
    lo=lr<FK[0]; y[lo]=p[0]+cs(FK[0],1)*(lr[lo]-FK[0]); hi=lr>FK[-1]; y[hi]=p[-1]+cs(FK[-1],1)*(lr[hi]-FK[-1])
    x_,y_=_pe(f,wk); vp=np.exp(2*y[:nD])+x_+y_
    return np.sqrt(vp),y[nD:nD+nH],y[nD+nH:]
# ---- chi^2
class Data:
    def __init__(s,eps=0.,tau=0.,drop=(),k6=(151.,14.),V=None,LHv=None,d23=(217.9,214.9),C=None,mask=None):
        s.eps,s.tau,s.drop=eps,tau,set(drop); s.V=V1.copy() if V is None else V; s.LH=LH.copy() if LHv is None else LHv.copy()
        s.EH=EH.copy()
        if LHv is None: s.LH[6]=math.log(k6[0])
        s.EH[6]=k6[1]/k6[0]; s.d23=d23
        C=C1 if C is None else C; s.mask=np.ones(17,bool) if mask is None else mask
        s.idx=np.where(s.mask)[0]; Cq=C[np.ix_(s.idx,s.idx)]+eps**2*np.eye(len(s.idx)); s.C=Cq
        s.Li=np.linalg.inv(np.linalg.cholesky(Cq))
        c2=C2*np.outer(EH[1:4],EH[1:4])+tau**2; s.L2=np.linalg.inv(np.linalg.cholesky(c2)); s.sag='H5' not in s.drop
        s.N=sum(NN[k] for k in DN if k not in s.drop)-(17-len(s.idx) if 'D1' not in s.drop else 0)
    def res(s,mod):
        vp,lh,lg=mod; o={}
        t=s.tau
        o['D1']=s.Li@(s.V[s.idx]-vp[s.idx])
        d=s.d23[0]-vp[17]; o['D2']=np.array([d/math.hypot(2.8,3)])
        d=s.d23[1]-vp[18]; o['D3']=np.array([d/math.hypot(3.4 if d<0 else 3.6,3)])
        q=s.LH-lh
        o['H1']=q[:1]/math.hypot(s.EH[0],t); o['H2']=s.L2@q[1:4]; o['H3']=q[4:5]/math.hypot(s.EH[4],t)
        o['H4']=q[5:6]/math.hypot(H4p if q[5]<0 else H4m,t)
        if s.sag: o['H5']=np.array([math.sqrt(sag_of_curve(lg))])
        o['H6']=q[6:7]/math.hypot(s.EH[6],t);o['H7']=q[7:8]/math.hypot(s.EH[7],t)
        for k in s.drop: o.pop(k,None)
        return o
def rows(D,mod): return {k:float((v**2).sum()) for k,v in D.res(mod).items()}
def fit(D,fun,x0,step,prior=None,lo=None,hi=None):
    """least squares; fun(x)->model; prior list of (index,mean,sig). returns x,cov,chi2tot,rows"""
    x0=np.array(x0,float);step=np.array(step,float)
    def F(u):
        x=u*step; o=D.res(fun(x)); v=[o[k] for k in DN if k in o]
        if prior: v.append(np.array([(x[i]-a)/b for i,a,b in prior]))
        return np.concatenate(v)
    bd=(-np.inf if lo is None else np.array(lo)/step, np.inf if hi is None else np.array(hi)/step)
    r=least_squares(F,x0/step,bounds=bd,diff_step=1e-3,x_scale=1.,max_nfev=80)
    J=r.jac
    try: cov=np.linalg.inv(J.T@J)*np.outer(step,step)
    except Exception: cov=np.full((len(x0),)*2,np.nan)
    x=r.x*step; return x,cov,float(2*r.cost),rows(D,fun(x))
PRI=[(0,1.,.105)]
def fitB(D,f,prior=PRI,**kw): return fit(D,lambda x:formB(f,s=x[0],**kw),[1.05],[.05],prior)
def fitBab(D,f,prior=PRI,**kw): return fit(D,lambda x:formB(f,s=x[0],A=math.exp(x[1]),b=x[2],**kw),[1.05,0.01,-.02],[.05,.02,.02],prior)
def fitN(D,f,wk='told'):
    best=None
    for st in ([1.,12.0,1.1],[1.,11.8,1.3],[1.,12.3,.8]):
        q=fit(D,lambda x:nfw(f,x[0],x[1],x[2],wk=wk),st,[.05,.05,.05],PRI,lo=[.3,10.5,-.3],hi=[2.,14.,2.3])
        if best is None or q[2]<best[2]: best=q
    return best
def word(x): x=abs(x); return 'HOLDS' if x<=2 else ('LEANS' if x<=3 else 'BREAKS')
def lane(D,f,**kw):
    x,c,ch,rw=fitB(D,f,**kw); y,cy,ch2,_=fitBab(D,f,**kw)
    p=float(chi2d.sf(ch,D.N)); sb=y[2]/math.sqrt(cy[2,2]); sl=y[1]/math.sqrt(cy[1,1])
    ov='FITS' if p>=.05 else ('STRAINED' if p>=.0027 else 'DOES NOT FIT')
    w='ONE FIELD FITS' if (abs(sb)<=2 and abs(sl)<=2 and ov=='FITS') else ('BREAKS' if (abs(sb)>3 or abs(sl)>3 or ov=='DOES NOT FIT') else 'STRAINED')
    return dict(s=float(x[0]),es=float(math.sqrt(c[0,0])),chi2=ch,prior=float(((x[0]-1)/.105)**2),N=D.N,p=p,overall=ov,b=float(y[2]),eb=float(math.sqrt(cy[2,2])),lnA=float(y[1]),elnA=float(math.sqrt(cy[1,1])),s_ab=float(y[0]),chi2_ab=ch2,shape=word(sb),level=word(sl),nb=float(sb),nl=float(sl),word=w,rows=rw)
