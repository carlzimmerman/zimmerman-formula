from data2 import *
k=(np.abs(B)<9)&(d>50)&(d<140)
for lo in (175,180,182.5,185,187.5,190,192.5,195):
    q=k&(lt>=lo)&(lt<lo+2.5); o=np.argsort(lt[q]); print("lt %.1f-%.1f"%(lo,lo+2.5),"n",q.sum(),"d:",np.round(np.sort(d[q]),0).astype(int), "B %.1f"%np.mean(B[q]) if q.any() else "")
q=k&(lt>=185)&(lt<190)&(d>60)&(d<130); print("bin 185-190:",[(round(float(a),1),round(float(b),1),round(float(c),1)) for a,b,c in zip(lt[q],B[q],d[q])])
z_=np.load(WORK+"rrl.npz"); 
for lo in (180,185,190,195): q=(np.abs(B)<9)&(lt>=lo)&(lt<lo+5); print("l,b of bin",lo,np.round(np.median(z_['l'][q]),0),np.round(np.median(z_['b'][q]),0),"all stars",q.sum())
a=conv(63.2,50.9); c=conv(167.6,91.1); print("Hernitschek converted",a,c,"psi",c[1]-a[1]); 
for bt in (-9,0,9): print("beta",bt,conv(63.2,50.9,bt),conv(167.6,91.1,bt))
# all trailing options: bin start x min stars x weights
for st in (0,1,2,2.5,3,4):
    for mn in (4,6,8,10):
        out=[]
        for arm in 'LT':
            lo,hi,a_,b_=ARMS[arm]; kk=(np.abs(B)<9)&(d>=a_)&(d<=b_); sm=[(x+2.5,d[kk&(lt>=x)&(lt<x+5)],B[kk&(lt>=x)&(lt<x+5)]) for x in np.arange(lo+st,hi,5)]
            sm=[s for s in sm if len(s[1])>=mn]; ph=[];rr=[];ee=[]
            for l0,x,_ in sm:
                c=fitmix(x,a_,b_,nstart=8); r_,p_=conv(l0,c[1]); e=max(c[2]/math.sqrt(max(c[0]*len(x),1)),0.05); ph.append(p_);rr.append(r_);ee.append(e)
            out.append((turn(ph,rr,ee),len(sm)))
        (tL,nL),(tT,nT)=out; print("start +%.1f min %d"%(st,mn),"L",np.round(tL,1) if tL else None,"T",np.round(tT,1) if tT else None,"nT",nT,"psi","%.1f"%(tT[1]-tL[1]) if tL and tT else None)
