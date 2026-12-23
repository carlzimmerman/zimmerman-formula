from model import *
import sys
C0=299792.458
B=ALL
def mod(**kw):
    d=B.copy()
    for k,v in kw.items(): d[k]=v
    return d
def incq(q,q0):
    return np.degrees(np.arccos(np.sqrt(np.clip((q**2-q0**2)/(1-q0**2),0,1))))
z=lambda x:x.Vhel.values/C0
lq2=np.where(B.W50<=400,B.SNR*np.sqrt(B.W50/200),B.SNR*B.W50/np.sqrt(400*200.))
early=lambda x:x.S_morphtype.fillna('').str.match(r'^(E|S0|SB0|SAB0|SA0|Sa|SBa|SABa|DEV|REX|dSph|\.E)').values & ~x.S_morphtype.fillna('').str.match(r'^(Sab|SBab)').values
def r50kpc(x): return x.S_r_sma50.values/206265*x.Dist.values*1e3
raw_l=(json.load(open(os.path.join(GIV,'apf1_light.json')))['fr'])
def kcor(x,l): zz=z(x); return l+2*np.log10(1+0.78*zz)+0.36*zz-0.7547*1.8*zz
def turb(x,W):  # Verheijen & Sancisi style, half-peak line, sigma 10 km/s, k=1.18 x2; at least 40 per cent of the width kept
    w=2*1.177*10.; return np.sqrt(np.maximum(W**2-w**2,(0.4*W)**2))
Wid=lambda p1,e=0.0285,p0=PR['p0']:dict(p0=p0,p1=p1,cov=np.diag([0.0055**2,e**2]))
S=[ # name, options, data
('CHOICES',None,None),
('no averaging',dict(sig=0),None),('averaging, flat counts',dict(edd='flat'),None),('star error 0.06',dict(sig=0.06),None),('star error 0.18',dict(sig=0.18),None),
('counts deconvolved',dict(deconv=15),None),('counts smoothed 0.05',dict(bw=0.05),None),('counts smoothed 0.2',dict(bw=0.2),None),('counts at given gas mass',dict(edd='2d'),None),
('lensing joined smoothly',dict(lens_smooth=1),None),('lensing straight line',dict(lens_fit=1),None),('behroozi virial to 200c',dict(behroozi_conv=1),None),('relations without scatter',dict(noscatter=1),None),
('all Duffy conc',dict(concall='duffy'),None),('all Dutton-Maccio conc',dict(concall='dm14'),None),
('floor 0',dict(floor=0.0),None),('floor 0.004',dict(floor=0.004),None),('floor 0.012',dict(floor=0.012),None),('floor 0.016',dict(floor=0.016),None),('floor 0.025',dict(floor=0.025),None),
('floor not in made-up',dict(mockfloor=0),None),
('disc thickness 0.13',{},mod(i1=incq(B['b/a'],0.13),i2=incq(B.S_ba,0.13))),('disc thickness 0.25',{},mod(i1=incq(B['b/a'],0.25),i2=incq(B.S_ba,0.25))),
('ATTACKS',None,None),
('width/(1+z)',dict(fn_w=lambda x,W:W/(1+z(x))),None),('width/(1+z), calib +0.004',dict(fn_w=lambda x,W:W/(1+z(x)),width=Wid(PR['p1'],p0=PR['p0']+0.004)),None),
('K-correction, lum. dist.',dict(fn_star=kcor),None),
('turbulence off, 10 km/s',dict(fn_w=turb),None),
('width slope 1.00',dict(width=Wid(1.0)),None),('width slope 0.95',dict(width=Wid(0.95)),None),('width slope 0.85',dict(width=Wid(0.85)),None),('width slope err x2',dict(width=Wid(PR['p1'],0.057)),None),
('no neighbour in 1.75 arcmin',dict(fn_cut=lambda x,a,b:(x.nbA+x.nbA2).values==0),None),('no neighbour in 3.5 arcmin',dict(fn_cut=lambda x,a,b:(x.nbB+x.nbB2).values==0),None),('no neighbour in 6 arcmin',dict(fn_cut=lambda x,a,b:(x.nbC+x.nbC2).values==0),None),
('line quality 20',dict(lq=20),None),('line quality 30',dict(lq=30),None),('line quality flux-fair',{},mod(lq=lq2)),
('beyond 40 Mpc',dict(Dmin=40),None),('nearer than 100 Mpc',dict(fn_cut=lambda x,a,b:x.Dist.values<100),None),
('tilt 50-70',dict(imin=50,imax=70),None),('tilt 45-60',dict(imax=60),None),('tilt 70-80',dict(imin=70),None),('tilts within 3',dict(ditilt=3),None),
('no early types',dict(fn_cut=lambda x,a,b:~early(x)),None),('sersic below 2.5',dict(fn_cut=lambda x,a,b:x.S_sersic.values<2.5),None),
('ring beyond 4 half-light',dict(fn_cut=lambda x,a,b:1.1*0.5*10**(0.506*b-3.293)>4*r50kpc(x)),None),
('gas-rich half',dict(fn_cut=lambda x,a,b:(b-a)>-0.45),None),('gas-poor half',dict(fn_cut=lambda x,a,b:(b-a)<=-0.45),None),
('9.0 to 11.25',dict(mlo=9,mhi=11.25),None),('9.0 up',dict(mlo=9),None),('to 11.25',dict(mhi=11.25),None),('10.0 up',dict(mlo=10),None),
('speeds 60-230 bins',dict(mlo=9.25,mhi=11.0),None),
('red lensing halos',dict(red=1),None),
('a0 free (law only)',dict(),None),
]
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2]); tag=sys.argv[3]; res={}
    for nm,o,dat in S[lo:hi]:
        if o is None: print('==',nm); continue
        for rd in ('logmean','meanlog'):
            q=Run(rd,o,data=dat).go(nmock=40,nbig=160); res[rd+'|'+nm]=q; s=f"{nm:28s} {rd:7s} n {q['n']:4d}"
            for ft in FOOT:
                R=q['foot'][ft]; s+=f" | {ft[:5]} {R['big']['lane'][:8]:8s}({R['w40']['lane'][:4]}) "+' '.join(f"{q['G'][ft][h]:+.0f}{R['big'][h]['word'][0]}" for h in HAL)+f" law {R['big']['law']['chi2']:.0f}/{R['big']['law']['limit']:.0f} {R['big']['law']['word'][:4]}"
            print(s,flush=True); json.dump(res,open(os.path.join(HERE,f'attack_{tag}.json'),'w'))
