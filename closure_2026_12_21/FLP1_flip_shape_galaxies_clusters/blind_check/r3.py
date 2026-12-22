import json, sys, io, contextlib, math, numpy as np
sys.dont_write_bytecode=True
R=''; B=R+'closure_2026_11_30/RNP1_no_power_rows_reread/'
D=json.load(open(B+'rnp1_groups.json'))['foot']; L={}
rows=[l.rstrip('\n').split('\t') for l in open(R+'real_research/data/lovisari2015_groups.tsv') if l[0]!='#']
for f in rows[1:]: L[f[0]]=dict(zip(rows[0][1:],map(float,f[1:])))
for ft in D:
    for br in ('primary','B-FOLD','B-R3x0.8','B-MEAS'):
        p=D[ft][br]['per']; inn=[q for q in p if not q['above']]; r=[L[q['name']]['R2500_kpc']/q['R3'] for q in inn]
        print(ft,br,'below v*:',len(inn),'above:',[q['name'] for q in p if q['above']],'R3 %.0f-%.0f kpc; R2500/R3 %.3f-%.3f med %.3f; v200/v* all %.2f-%.2f'%(min(q['R3'] for q in inn),max(q['R3'] for q in inn),min(r),max(r),np.median(r),min(q['v200']/q['vstar'] for q in p),max(q['v200']/q['vstar'] for q in p)),flush=True)
P=R+'closure_2026_11_12/SRJ1_settled_joint_clusters/srj1.py'; code=open(P).read(); S={'__file__':P,'__name__':'srj1_lib'}; sys.argv=[P]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(code[:code.index('# ================================================================== CHECKS')],P,'exec'),S)
G,MS,K=6.6743e-11,1.98841e30,3.0856775814913673e19
LOV={g['name']:g for g in S['LOV']}
for ft,a0 in (('canonical',9.3603e-11),('alt',1.1312e-10)):
    q=[];q2=[];fcs=[];ex=[]
    for p in D[ft]['primary']['per']:
        nm=p['name']; d=L[nm]; g=LOV[nm]; M5=d['M500_1e13']*1e13; r=d['R2500_kpc']; Mh=d['M2500_1e13']*1e13
        st=1.7e12*(M5/1e14)**.6; Mb=d['Mgas2500_1e12']*1e12+.6*st
        R2,M200,_=S['solve_R200'](g['g5']+float(S['kvm18'](g['M5'])),g['R5'],g['z']); lg=math.log10(M200)
        m=lambda x: float(S['m_native'](np.array([x]),lg)[0]); share=S['FCOLD']*M200*m(1.); v=p['v200']
        fc=min(max(.5*(1-(S['VST'][ft]/v)**2),0),1); W=1.5*v*v/(1.5*v*v+225)
        gb=G*Mb*MS/(r*K)**2; law=Mb*(math.sqrt(1+4*a0/gb)-1)/2
        C=fc*share*m(r/R2)/m(1.)+min(W*law,(1-fc)*share); C=C if not p['above'] else S['FCOLD']*M200*m(r/R2)
        ref=S['FCOLD']*M200*m(r/R2)
        q.append(Mh/(Mb+C)); q2.append(Mh/(Mb+law)); fcs.append(fc); ex.append((Mb+ref)/Mh)
        print('%-16s fc %.2f above %s cold: code %.2e bare law %.2e reference %.2e needed %.2e | Q code %.2f bare law %.2f reference %.2f'%(nm,fc,p['above'],C,law,ref,Mh-Mb,q[-1],q2[-1],Mh/(Mb+ref)))
    print(ft,'fc range %.2f-%.2f median Q: RNP1/SRJ1 code layout %.2f, bare law %.2f, reference %.2f'%(min(fcs),max(fcs),np.median(q),np.median(q2),1/np.median(ex)),flush=True)
