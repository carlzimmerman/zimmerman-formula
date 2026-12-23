from core import *
gal=[q for q in S0 if use(q,"main")]
res={}
for foot in ("canonical","alt"):
    m,x,ye,yi=table(gal,"law_"+foot); d=ye-yi
    s,sc,keep,r,w,p,X=slope(m,x,d,full=True)
    n=len(m); lo=[]
    for i in range(n):
        k=np.arange(n)!=i; lo.append(slope(m[k],x[k],d[k]))
    lo=np.array(lo); inf=lo-s; o=np.argsort(-np.abs(inf))
    print(foot,"slope",round(s,4),"drop-one range",lo.min().round(4),lo.max().round(4))
    # drop the k strongest helpers of the negative slope
    h=np.argsort(-inf)
    for k in (1,3,5,8,10):
        kk=np.ones(n,bool); kk[h[:k]]=False; print("  without the",k,"that pull it down most:",slope(m[kk],x[kk],d[kk]).round(4), end="")
        kk=np.ones(n,bool); kk[np.argsort(inf)[:k]]=False; print("   without the",k,"that pull it up most:",slope(m[kk],x[kk],d[kk]).round(4))
    if foot=="canonical":
        for i in o[:7]:
            q=gal[i]; ins,e=window(q,"main")
            print("%s %s sv %s flag %d m %.2f x %+.2f d %+.3f edge %+.3f in %+.3f infl %+.4f inc %.0f ba %.2f n %.1f Rd %.1f D %.1f morph %s broken %.2f sep %.0f"%(q["name"],q["alt"],q["sv"],q["flag"],m[i],x[i],d[i],ye[i],yi[i],inf[i],q["inc"],q["ba"],q["sersic"],q["rs"],q["D"],q["morph"],q["broken"],q["sep"]))
            rr,b,lms,mm,xx=prep(q); vl=np.sqrt(law_v2(rr,b,foot)); print("    R",q["R"],"\n    V",q["V"],"\n    eV",q["eV"],"\n    law",vl.round(0),"\n    bar",np.sqrt(np.maximum(b,0)).round(0),"in",np.where(ins)[0],"INC",q["INC"],"PA",q["PA"],"SHI",q["S"],"MHI %.2e"%q["MHI"])
        np.savez("tab.npz",m=m,x=x,ye=ye,yi=yi)
# plain checks: OLS, Theil-Sen like, weighted
m,x,ye,yi=table(gal,"law_canonical"); d=ye-yi
print("OLS",slope(m,x,d,k=1e6).round(4),"Huber k=1",slope(m,x,d,k=1.0).round(4),"k=0.5 (near median)",slope(m,x,d,k=.3).round(4))
sg=[]
for q in gal:
    ins,e=window(q,"main"); f=np.maximum(q["eV"],3.3)/q["V"]/2.3026
    sg.append(math.hypot(f[e],np.median(f[ins])/math.sqrt(max(1,ins.sum()))))
sg=np.array(sg); w0=1/(sg**2+0.05**2); w0/=w0.max()
print("weighted by listed errors",slope(m,x,d,w0=w0).round(4),"median listed error of d",np.median(sg).round(3)," errors<0.06 only: n",(sg<.06).sum(),slope(m[sg<.06],x[sg<.06],d[sg<.06]).round(4))
