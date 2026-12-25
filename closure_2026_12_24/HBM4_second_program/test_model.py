"""Known answers for the population part: galaxy likelihood and chance against random draws; densities; speed."""
import sys,time,numpy as np,load as ld,lines as ln,model as md,sky
rng=np.random.default_rng(5); data=ld.load(); t=time.time(); G=md.Grid('std'); print('grid',round(time.time()-t,1),G.M,G.nI)
a0=ld.A0['canonical']; sel={'A':[3,40,77],'C':[2,11,30]}; small={s:{k:(v if k=='spec' else np.asarray(v)[sel[s]]) for k,v in data[s].items()} for s in 'AC'}
for s in 'AC': small[s]['spec']=[data[s]['spec'][j] for j in sel[s]]
P,d=sky.plant(G,data,-.2,3,a0); dd={}; lnL={}
for s in 'AC':
    g,sp=P[s]; gs={k:(v if k=='spec' else np.asarray(v)[sel[s]]) for k,v in g.items()}; sps=[sp[j] for j in sel[s]]; t=time.time(); dd[s]=sky.tables(G,gs,sps,which=s); print('table seconds per galaxy',(time.time()-t)/3)
    lnL[s]=[ln.lnlike(*sps[i],gs['cz'][i],np.hypot(gs['rms'][i],30*gs['S'][i]/gs['W50'][i]),G.tm) for i in range(3)]
from scipy.interpolate import RegularGridInterpolator as RI
M=md.Model(G,dd,a0)
for trial in range(2):
    p=M.start(rng); d=M.full(p); o=M.like(p,True)
    for s in 'AC':
        g=dd[s][0]
        for j in range(3):
            n=200000; x=sky.draws(rng,d,d['D'],s,ld.vlaw(g,a0)[j],g['xR'][j],n,ln.KP,G,sky.chance(g,j,s,d)); Lf=np.einsum('sa,rb,uc,cab->usr',G.Bs,G.Br,G.Bu[::2],lnL[s][j]-lnL[s][j].max(),optimize=True)
            l=np.exp(RI((G.uf[::2],G.sf,G.rf),Lf,bounds_error=False,fill_value=-60.)((x['u'],x['sig'],x['rt']))); qi=np.sqrt(x['ci']**2*(1-d['q0']**2)+d['q0']**2); e=d['e'+s]; y=1-g['q'][j]; nu=1-qi
            pq=y/e**2*np.exp(-(y-nu)**2/2/e**2)*md.i0e(y*nu/e**2); t=l*pq; z=x['p'].mean(); ch=sky.chance(g,j,s,d)(g['W50'][j]); mc=np.log(t.mean())+np.log(ch)-np.log(z)
            print(trial,s,j,'lnL %.3f draws %.3f +- %.3f | chance %.4f draws %.4f +- %.4f'%(o[s][j],mc,t.std()/t.mean()/n**.5,o[s+'Z'][j],z,x['p'].std()/n**.5))
y=np.linspace(0,1.8,4001); print('Rice sums to',[round(float(np.trapezoid(y/e**2*np.exp(-(y-.4)**2/2/e**2)*md.i0e(y*.4/e**2),y)) if hasattr(np,'trapezoid') else float(np.trapz(y/e**2*np.exp(-(y-.4)**2/2/e**2)*md.i0e(y*.4/e**2),y)),5) for e in (.02,.1,.2)])
