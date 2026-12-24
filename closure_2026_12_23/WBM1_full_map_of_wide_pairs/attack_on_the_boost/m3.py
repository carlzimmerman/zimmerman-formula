from mock import *
if __name__=="__main__":
    init(); P=mp.get_context("fork").Pool(4)
    C=[("vt-error cut (Rice approx)",dict(vtcut=True)),("mass scatter 5%",dict(Mtrue=.05)),("mass scatter 10%",dict(Mtrue=.1)),("mass scatter 20%",dict(Mtrue=.2)),("hidden star mass+light",dict(triM=True)),("trip share .179->.36 with s",dict(trip=st(.179,.36))),("trip .10->.50",dict(trip=st(.1,.5))),("unbound/chance 0.3% flat",dict(unb=st(.003,.003))),("unbound 0->3%",dict(unb=st(0,.03))),("unbound 0->10%",dict(unb=st(0,.1)))]
    for s in("near","far"):
        b=run(P,s,{},n=32); line(s+" base",b); 
        for n,k in C: line("  "+n,run(P,s,k,n=32),b)
