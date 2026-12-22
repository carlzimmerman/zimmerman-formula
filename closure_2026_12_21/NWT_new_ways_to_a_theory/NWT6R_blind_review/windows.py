"""Part 2 and attacks (a), (e): own solver on both footings, both laws; windows in C, a1, field."""
from blind_solver import *
P=5.2e-27; G=dict(Nr=1500,Nm=120,L=24); CC={"canonical":1.03,"alt":1.15}; A0={"canonical":9.3603e-11,"alt":1.1312e-10}
def parts(ft,g,law,a1=5.):
    a0=A0[ft]; u=-3*a0/np.sqrt(GM/a0); o=run(newt(g*1e-10/a0,law),law,lor(a1),**G); return u*o[1],u*o[2]
for ln,law in (("form B",nu_simple),("Route A",nu_exp)):
    for ft in A0:
        C=CC[ft]; lo=[];hi=[]
        for g in (1.778,1.9,2.32):
            b,e=parts(ft,g,law); l,h=((P-b)/e)**.5,((-P-b)/e)**.5; lo.append(l);hi.append(h)
            print("%-7s %-9s %.3f Q2(beta=0) %.3e K %.3e total %+.3e = %+.2f line; C window %.3f-%.3f (%+.1f%% %+.1f%%)"%(ln,ft,g,b,e,b+C*C*e,(b+C*C*e)/P,l,h,100*(l/C-1),100*(h/C-1)),flush=True)
        print("   C window common to the three fields %.3f-%.3f (%+.1f%% %+.1f%%)"%(max(lo),min(hi),100*(max(lo)/C-1),100*(min(hi)/C-1)))
        f=lambda g,s:sum(np.array(parts(ft,g,law))*[1,C*C])-s*P
        ge=sorted(brentq(f,1.0,3.2,args=(s,),xtol=1e-3) for s in (1,0,-1)) 
        print("   field window %.3f-%.3f, zero at %.3f; width +-%.0f%% about its middle"%(ge[0],ge[2],ge[1],100*(ge[2]-ge[0])/(ge[2]+ge[0])),flush=True)
        if ln=="form B":
            fa=lambda a1,s:sum(np.array(parts(ft,1.9,law,a1))*[1,C*C])-s*P
            print("   a1 scan at 1.90, Q2/line:"," ".join("%.1f:%+.2f"%(a,fa(a,0)/P) for a in (2.5,3,4,5,6,8,12)),flush=True)
