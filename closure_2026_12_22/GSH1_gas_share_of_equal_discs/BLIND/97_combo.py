from core import *
n=load(); nn=(~n.nb).values; m=main_cut(n); a=n[m]
def bet(k=0.,own=False,dist=False,ft='canonical',D=a.distance.values,S=None):
    S=S or Sample(a.ms,a.mg,np.hypot(a.mass_err,.05),a.W_50,a.s_inc,pool_ms=n.ms.values[nn],pool_mg=n.mg.values[nn])
    x0=S.mg-S.ms-usual(np.log10(10**S.ms+10**S.mg)); o=S.ms; S.ms=o+k*x0
    P=dict(dslope=.959-P1,dlean=-.004-LEAN) if own else {}
    b,mt,x,y,A,bb,r,sc=S.beta('law',ft,P,full=True); S.ms=o
    if dist:
        e=np.r_[0,40,70,100,130,160,200,250,1e3]; q=np.digitize(D,e)-1; DD=np.zeros((len(q),8)); DD[np.arange(len(q)),q]=1; DD=DD[:,DD.sum(0)>0]
        b=huber(np.c_[A[:,:-1],DD[:,1:],A[:,-1:]],y)[0][-1]
    return b
for ft in A0:
    print(ft,'star mass tilt -0.08 alone %.4f | own width rule alone %.4f | distance steps alone %.4f | own rule + steps %.4f | all three %.4f'%(bet(-.08,ft=ft),bet(0,True,ft=ft),bet(0,False,True,ft=ft),bet(0,True,True,ft=ft),bet(-.08,True,True,ft=ft)),flush=True)
d=pd.read_pickle('alfalfa.pkl'); q=((d.mt>9)&(d.mt<11.5)).values; t=d[q]
S=Sample(t.ms,t.mg,np.hypot(t.e_logMHI,.05),t.W50,t.inc,pool_ms=d.ms.values,pool_mg=d.mg.values,p0=-.046,p1=.896)
print('ALFALFA: %.4f with distance steps %.4f'%(bet(S=S),bet(S=S,dist=True,D=t.Dist.values)))
