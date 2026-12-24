# extra rows, added after the main near result was seen; reasons: hidden stars and evolved stars are what B leans on most
import sys,json; from model import *
import model
src=open(HERE+'model.py').read()
which=sys.argv[1]; D_=load(which); T=dict(np.load(f'realT_{which}_off.npz')); ok=np.hypot(*(D_['u']+D_['persp']).T)<D_['umax']*1.01
class FitG(Fit):   # kap = power of separation in the share of slow hidden stars, prior +-0.5
    def per(s,x):
        g=x[8]; lm=s.lm; x=x.clone(); x[8]=0; h=x[5]*torch.exp(g*(s.ls-np.log(5e3))); return s._p(x,torch.clamp(h,max=.85-x[4].item()))
    def pr(s,x):
        v,g,H=super().pr(x); v+=.5*x[8]**2*(4-100); g[8]=4*x[8]; H[8,8]=4; return v,g,H
code=src[src.index('    def per(s,x):'):src.index('    def nlp(s,x):')].replace('def per(s,x):','def _p(s,x,hs):').replace('B,lnM,ac,aw,hf,hs,c,lnn,kap=x','B,lnM,ac,aw,hf,_h,c,lnn,kap=x')
ns={}; exec('from model import *\nclass _T:\n'+code,ns); FitG._p=ns['_T']._p
model.BND[8]=(-1.2,1.2)
a0=FOOT['canonical']
def show(tag,F):
    x,v,e=F.profile(); print(which,tag,F.n,'B %.3f -%.3f +%.3f'%(x[0],*e),dict(zip(NAMES[1:],x[1:].round(3))),'nlp %.2f'%v,flush=True); open('extra.jsonl','a').write(json.dumps(dict(which=which,row=tag,x=x.round(4).tolist(),eB=np.round(e,4).tolist(),v=v))+'\n')
if __name__=='__main__':
  show('slow share free with separation (kap=power)',FitG(D_,T,a0,mask=ok,fix={'kap':None}))
  ms=(D_['MG1']>3.5)&(D_['MG2']>3.5)&(D_['M2']!=.62)&(D_['M1']!=.62); show('main sequence only, both M_G>3.5',Fit(D_,T,a0,mask=ok&ms))
  M=D_['M1']+D_['M2']; md=np.median(M)
  show('light half',Fit(D_,T,a0,mask=ok&(M<md))); show('heavy half',Fit(D_,T,a0,mask=ok&(M>=md)))
  show('north b>0',Fit(D_,T,a0,mask=ok&(np.load(D+f"stars_{which}.npz")['b1']>0))); show('south b<0',Fit(D_,T,a0,mask=ok&(np.load(D+f"stars_{which}.npz")['b1']<0)))
