from bl import *
rg=np.random.default_rng(0)
for s,n,b in ((150,2000,.3),(250,500,.5),(120,100,.4)):
    r=[]
    for t in range(200):
        nb=rg.binomial(n,b); v=np.r_[rg.normal(0,s,n-nb),rg.uniform(-1500,1500,nb)]; r.append(np.histogram(np.abs(v[np.abs(v)<1500]),NB,(0,1500))[0])
    q=fitw(np.array(r)); print(s,n,b,'mean s2 ratio',np.mean(q)/s**2,'+-',q.std()/s**2/np.sqrt(200),'scatter',q.std()/s**2,'median s',np.sqrt(np.median(q)))
print(ACK,'AH',AH,'OBS',OBS)
print('nfw check M(Rv)/Mv',nfwmass(np.array([250.]),1e12,250.,150.))
