from mock import *
if __name__=="__main__":
    init(); P=mp.get_context("fork").Pool(4)
    import time; t=time.time()
    C=[("no triples",dict(trip=0)),("no frame term",dict(frame=False)),("no frame, no RV",dict(frame=False,rv=False)),("no depth",dict(depth=False)),
    ("boost law can",dict(boost=(1.1614,wbp.A0_CAN))),("boost alt",dict(boost=(1.1917,wbp.A0_ALT)))]
    for s in("near","far"):
        b=run(P,s,{}); line(s+" base",b); 
        for n,k in C: line("  "+n,run(P,s,k),b)
        print(time.time()-t)
