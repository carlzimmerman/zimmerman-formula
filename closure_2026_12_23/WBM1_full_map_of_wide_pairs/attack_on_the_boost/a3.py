from a2 import *
def jobn(a):
    s,seed,al,inf,tr=a; z=ZZ[s]; sep,v,M,dE=z.obs(seed,full=True,elaw=lin(al,al),inf=inf,trip=tr,vtcut=True); q=cos2(z,dE); x=np.log(z.D['sep']/6); return np.polyfit(x,q,1)[0]
if __name__=="__main__":
    init(); P=mp.get_context("fork").Pool(2)
    for s in("near","far"):
        for al,inf,tr in((1.37,1.,.179),(1.37,1.5,.179),(1.37,1.,st(.1,.5))):
            x=P.map(jobn,[(s,7000+k,al,inf,tr) for k in range(16)]); print(s,al,"err x",inf,"trip","rising .1-.5" if callable(tr) else tr,"slope %.4f+-%.4f sky sd %.4f"%(np.mean(x),np.std(x)/4,np.std(x,ddof=1)),flush=True)
