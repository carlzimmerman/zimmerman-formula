import lib as L, math, json
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=200)
ET=json.load(open(WK+'epstau.json')); E,T=ET['eps'],ET['tau']; out={}
D=Data(E,T); dR=abs(R1[:,None]-R1[None,:]); ST=C1+4.5**2*np.exp(-dR/2.)
print('--- (e) leave out one ring; and pairs at one radius')
for f in FT:
    b=lane(D,f)
    for i in range(17):
        k=np.ones(17,bool);k[i]=False; r=lane(Data(E,T,mask=k),f); print('  %s without %s %.1f: chi2 %.1f p %.1e b %+.1f lnA %+.1f %s'%(f[:3],'C' if CE[i] else 'g',R1[i],r['chi2'],r['p'],r['nb'],r['nl'],r['word'])); out['ring %s %d'%(f,i)]=(r['chi2'],r['word'])
print('--- (e) one published number moved to what the model itself wants, both error treatments')
for f in FT:
    for tn,mk in (('rules',lambda **k:Data(E,T,**k)),('stream4.5',lambda **k:Data(0,T,C=ST,**k))):
        b=lane(mk(),f); mo=formB(f,s=b['s'])
        print(' ',f,tn,'base',b['word'],'chi2 %.1f'%b['chi2'])
        for nm in ('D2','D3','H1','H3','H4','H6','H7'):
            if nm=='D2': d=mk(d23=(mo[0][17],214.9))
            elif nm=='D3': d=mk(d23=(217.9,mo[0][18]))
            else:
                i={'H1':0,'H3':4,'H4':5,'H6':6,'H7':7}[nm]; q=LH.copy(); q[i]=mo[1][i]; d=mk(LHv=q)
            r=lane(d,f); print('    %s moved: chi2 %.1f p %.1e b %+.1f lnA %+.1f %s'%(nm,r['chi2'],r['p'],r['nb'],r['nl'],r['word'])); out['move %s %s %s'%(f,tn,nm)]=(r['chi2'],r['word'])
print('--- star mass prior: other sizes and centres')
for f in FT:
    for mu,sg_ in ((1.,.105),(1.,.05),(1.,.21),(.9,.105),(1.1,.105),(1.2,.105)):
        pr=[(0,mu,sg_)]; x,c,ch,_=fitB(D,f,prior=pr); y,cy,c2,_=fitBab(D,f,prior=pr); print('  %s prior %.2f+-%.3f: s %.2f chi2 %.1f p %.1e b %+.3f (%+.1f) lnA %+.3f (%+.1f) s_ab %.2f'%(f[:3],mu,sg_,x[0],ch,chi2d.sf(ch,30),y[2],y[2]/cy[2,2]**.5,y[1],y[1]/cy[1,1]**.5,y[0]))
print('--- a0 x 2 (mistake M2) with the star mass held')
for f in FT:
    for s in (1.,lane(D,f)['s']): print('  ',f,'s %.2f'%s,'chi2 %.1f -> %.1f'%(sum(rows(D,formB(f,s=s)).values()),sum(rows(D,formB(f,s=s,a0=2.)).values())))
    r=lane(D,f,a0=2.); print('   refit',r['s'],r['chi2'],{k:round(v,1) for k,v in r['rows'].items()})
print('--- a0 free by subsets')
for f in FT:
    for nm,DD in (('all',D),('stream4.5',Data(0,T,C=ST)),('no rings',Data(E,T,drop=('D1',))),('halo only',Data(E,T,drop=('D1','D2','D3'))),('plane only',Data(E,T,drop=DN[3:]))):
        for wk in ('told','direct'):
            q=fit(DD,lambda x:formB(f,s=x[0],a0=x[1],wk=wk),[1.,1.2],[.05,.05],PRI,lo=[.3,.1],hi=[2,8]); print('   %s %s %s a0 x %.2f +- %.2f = %.2e, s %.2f chi2 %.1f (N %d)'%(f[:3],nm,wk,q[0][1],q[1][1,1]**.5,q[0][1]*A0[f],q[0][0],q[2],DD.N))
print('--- Sagittarius map near form B: training points nearest')
for f in FT:
    U,_=nearTF(formB(f,s=1.)[2]); d=np.sqrt(((SU-U)**2).sum(1)); i=np.argsort(d)[:5]; print(f,'U',U,'interp chi2 %.2f'%sagU(U),'nearest',d[i],np.expm1(SC[i]))
    lv=formB(f,s=1.)[2]
    g=np.linspace(15,100,24); w=np.interp(np.log(g),np.log(RG),lv); print('   raw U of the curve itself',np.interp(np.log([20,45,100.]),np.log(RG),lv),'chi2 there %.2f'%sagU(np.interp(np.log([20,45,100.]),np.log(RG),lv)))
print('--- H rows: tau x1, all in the halo, form B alone with s=1')
DD=Data(E,T,drop=('D1','D2','D3'))
for f in FT: r=lane(DD,f); print(f,{k:r[k] for k in ('s','chi2','N','p','b','eb','lnA','elnA','word')},{k:round(v,1) for k,v in r['rows'].items()})
json.dump(out,open(WK+'attack_c.json','w'),indent=1)
