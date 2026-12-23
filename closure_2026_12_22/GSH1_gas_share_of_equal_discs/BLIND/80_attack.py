from core import *
from scipy.optimize import brentq
n=load(); n['sg']=np.hypot(n.mass_err,.05); m=main_cut(n); nn=(~n.nb).values
a=n[m].reset_index(drop=True)
S=Sample(a.ms,a.mg,a.sg,a.W_50,a.s_inc,pool_ms=n.ms.values[nn],pool_mg=n.mg.values[nn])
ft='canonical'; b0=S.beta('law',ft); print('beta',b0)
E=.0227
# A star scale
print('A star scale: beta at ds', {d:round(S.beta('law',ft,ds=d),4) for d in(-.2,-.1,.1,.2,.3,.4,.5,.6)})
# slope of star scale with x : ms -> ms - k x (gas-rich have less mass per light)
class T(Sample): pass
def with_shift(sh,P=None):
    o=S.ms; S.ms=o+sh; r=S.beta('law',ft,P); S.ms=o; return r
x0=(S.mg-S.ms-usual(np.log10(10**S.ms+10**S.mg)))
for k in(-.4,-.3,-.2,-.1,.1,.2): print('  star mass per light changed by %.1f dex per dex gas share: beta %.4f'%(k,with_shift(k*x0)))
gr=a.s_gr.values; cen=np.median(gr)
for k in(-.5,.3,.5,.8,1.2): print('  star mass per light + %.1f (g-r - %.2f): beta %.4f'%(k,cen,with_shift(k*(np.clip(gr,0,1.1)-cen))))
A,kk=design(np.log10(10**S.ms+10**S.mg),x0); print('  colour on gas share at one mass: %.3f mag per dex'%huber(A,gr)[0][-1], 'spread of colour',np.std(gr))
# B molecular gas
def h2(f,p): # molecular mass (with helium) f*M*^..., p: how it follows atomic gas at given star mass
    lx=np.interp
    def g(ms,mg):
        lf=np.interp(ms,[8.5,9.5,10,10.5,11,11.5],[-1.2,-1.0,-1.0,-1.1,-1.3,-1.6])
        med=np.interp(ms,[8,9,10,11,11.5],[8.7+.12,9.2+.12,9.6+.12,9.95+.12,10.1+.12])
        return np.log10(10**ms*(1+f*10**(lf+p*(mg-med))))
    return g
for f,p in((1,0),(1,.4),(2,0),(3,0),(5,0),(10,0),(1,-1)): print('B molecular gas x%.0f of the usual, follows atomic with power %.1f: beta %.4f'%(f,p,S.beta('law',ft,h2kind=h2(f,p))))
# C split
b,mt,x,y,A,bb,r,sc=S.beta('law',ft,full=True)
def sub(q,lab): 
    b=huber(design(mt[q],x[q])[0],y[q])[0][-1]; rg=np.random.default_rng(0); idx=np.where(q)[0]; o=[]
    for _ in range(40):
        i=rg.choice(idx,len(idx)); o.append(huber(design(mt[i],x[i])[0],y[i],it=10)[0][-1])
    print('C %-34s n %5d beta %.4f +- %.4f'%(lab,q.sum(),b,np.std(o)),flush=True)
D=a.distance.values
for lo,hi in((15,80),(80,130),(130,200),(200,400)): sub((D>lo)&(D<=hi),'distance %d-%d'%(lo,hi))
sub(a.s_knownz.values if 's_knownz' in a else a.knownz.values,'atlas redshift known')
for lo,hi in((15,20),(20,30),(30,60),(60,1e9)): sub(((a.snr>lo)&(a.snr<=hi)).values,'S/N %d-%d'%(lo,hi))
for lo,hi in((45,55),(55,65),(65,72),(72,80)): sub(((a.s_inc>lo)&(a.s_inc<=hi)).values,'tilt %d-%d'%(lo,hi))
Rk=a.s_r_sma50*D*1e3/206265; sb=np.log10(10**a.ms/(2*np.pi*Rk**2)/1e6).values
qs=np.quantile(sb[np.isfinite(sb)],[0,1/3,2/3,1]); 
for i in range(3): sub((sb>=qs[i])&(sb<=qs[i+1]),'star density third %d (%.1f-%.1f)'%(i+1,qs[i],qs[i+1]))
sub(gr<.5,'g-r<.5'); sub((gr>=.5)&(gr<.7),'g-r .5-.7'); sub(gr>=.7,'g-r>.7')
sub(a.s_sma_sb26.values>0 if 's_sma_sb26' in a else gr<9,'all'); sub((np.abs(x)<.5),'|x|<0.5'); sub((x<.6)&(x>-.6)&(a.sep.values<.5),'close match <0.5 arcmin')
# D extra terms
def extra(cols,lab):
    A,_=design(mt,x); Z=np.c_[A[:,:-1],np.array(cols).T,A[:,-1:]]; b=huber(Z,y)[0]; print('D with %s: beta %.4f, terms'%(lab,b[-1]),np.round(b[-1-len(cols):-1],4))
extra([np.log10(D)-2],'log distance'); extra([sb-np.median(sb)],'star density'); extra([gr-cen],'colour'); extra([np.log10(np.sin(np.radians(a.s_inc.values)))],'log sin tilt'); extra([np.log10(a.snr.values)-1.3],'log S/N')
extra([np.log10(1+a.z_opt.values)],'log(1+z)')
w=S.w; S.w=w/(1+a.z_opt.values); print('E widths/(1+z): beta %.4f'%S.beta('law',ft)); S.w=w
print('F helium 1.40 for 1.33: %.4f'%S.beta('law',ft,dg=np.log10(1.4/1.33)))
print('G lean 0.912 slope: %.4f'%S.beta('law',ft,dslope=.912-P1),' own calibration (slope .959, lean -.004): %.4f'%S.beta('law',ft,dslope=.959-P1,dlean=-.004-LEAN), ' lean -.008: %.4f'%S.beta('law',ft,dlean=-.008-LEAN))
# model-free: speed on gas share at one mass
A,_=design(mt,x); v=rule_speed(S.w,S.inc,DEF)+LEAN*x; print('H speed alone on gas share: %.4f; law forecast alone %.4f; without lean speed %.4f'%(huber(A,v)[0][-1],huber(A,v-y)[0][-1],huber(A,v-LEAN*x)[0][-1]))
print('scatter',sc)
print('KDE width',[(h,round(Sample(a.ms,a.mg,a.sg,a.W_50,a.s_inc,pool_ms=n.ms.values[nn],pool_mg=n.mg.values[nn],hf=h).beta('law',ft),4)) for h in(.5,1.2)])
print('density from the mass-cut sample itself: %.4f'%Sample(a.ms,a.mg,a.sg,a.W_50,a.s_inc).beta('law',ft))
