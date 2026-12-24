from lib import *
def Md(D): return D["gN"]*(np.asarray(D["sk"],float)*H.KAU)**2/H.G/H.MSUN
s,foot=sys.argv[1:3]; mx=M2(s,foot); D=real(s); M=Md(D)
for p in(0,-.03,-.05,-.08,-.12):
    k=(M/1.4)**p; print(s,foot,"vt ~ M^%.2f taken out"%p, summ(mx,mx.data(D["vt"]/k,D["gN"]*k*k,D["sk"])),flush=True)
