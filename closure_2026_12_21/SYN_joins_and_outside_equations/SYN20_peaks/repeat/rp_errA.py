from rp_core import *
for top,h in ((1e7,.02),(1e11,.02),(1e11,.01)):
    o=[]
    for w in (1e-4,1e-2,1,1e2,1e4):
        r=w**-.5; s,ls=sgrid(r,r,h,top); C=coeff(s,1+0*s,0*s,0*s,1,1.,1.); o.append(pull(r,0,s,ls,C)[0][0]/extra(w,1.)-1)
    print(top,h,["%.1e"%v for v in o])
