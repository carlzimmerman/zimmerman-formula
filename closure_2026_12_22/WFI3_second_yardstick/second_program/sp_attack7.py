"""WFI3 second program, attack (d) and (b): are companions lost near the centre, and rows with the same change made in all three catalogues."""
from sp_attack_common import *
um=load_um(C); si=load_simba(C); Bu=pickle.load(open(C+'/bu.pkl','rb')); Bs=pickle.load(open(C+'/bs.pkl','rb')); which=sys.argv[2]
def tabr(hm,blue,pi,R,dv,w,gid,r0,r1):
    """as make_tab with the inner edge r0 in place of 30 kpc and the inner zone ending at r1."""
    t=make_tab(hm,blue,pi,R,dv,w,gid=gid,rin=r1); f=lambda a,b:np.bincount(pi[(R>=a)&(R<b)&(abs(dv)<1500)],weights=w[(R>=a)&(R<b)&(abs(dv)<1500)],minlength=t.n)
    t.nin=f(r0,r1)+0.; t.n500=f(r0,500)+0.; k=(R>=r0)&(R<300)&(abs(dv)<1500); t.sp=pi[k]; t.sb=np.digitize(abs(dv[k]),VB)-1; t.sw=w[k]; return t
import sp_lib
def with_edge(r0,r1,fn):
    keep=sp_lib.AREA
    sp_lib.AREA=lambda a,b: keep(r0 if a==30 else a,b); 
    try: return fn()
    finally: sp_lib.AREA=keep
def compare(lab,skt_iso,Bu_,Bs_,r0=30,r1=150.,sc=None):
    sky_t=[tabr(t['hm'],t['blue'],t['pi'],t['R'],t['dv'],t['w'],None,r0,r1) for t in (skt[n,skt_iso] for n,*_ in SAMPLES)]
    def go():
        rng=np.random.default_rng(12); V=three(sky_t)[0]; DD=np.concatenate([three(sky_t,lambda t:[np.bincount(rng.integers(0,t.n,t.n),minlength=t.n).astype(float) for _ in range(50)]) for _ in range(4)]); Csk=cov(DD[:,:18])[0]
        H=halo_score(um,Bu_,rng); Z={}
        for dep in (None,2.):
            T=[(lambda k:tabr(b['m'][b['g']],np.zeros(len(b['g']),bool),b['pi'][k],b['R'][k],b['dv'][k],np.ones(k.sum()),b['g'],r0,r1))(np.ones(len(b['pi']),bool) if dep is None else abs(b['dz'])<dep) for b in Bu_]; P=[]; r2=np.random.default_rng(13)
            for m_ in STEPS:
                for _ in range(3):
                    L=link_labels(um,Bu_,sky,r2,m_,H)
                    for t,b,l in zip(T,Bu_,L): set_blue(t,l[b['g']])
                    P.append(three(T)[0])
            Z[dep]=read_line(np.array(P),V[18:])
        co_=Z[None]-Z[2.]; d=Z[None]-V[:18]
        for nm,s_ in (('g-r',-si.gr),('star formation',si.ssfr)):
            L=colour(Bs_,s_); T=[(lambda k:tabr(b['m'][b['g']],l[b['g']],b['pi'][k],b['R'][k],b['dv'][k],np.ones(k.sum()),b['g'],r0,r1))(abs(b['dz'])<2.) for b,l in zip(Bs_,L)]
            S=three(T)[0][:18]+co_; Cb=cov(cell_draws(si,T,200,31)[:,:18])[0]; Ch=cov(host_draws(T,200,31)[:,:18])[0]; w=np.linalg.solve(Csk[:9,:9],np.ones(9)); w/=w.sum(); w2=np.linalg.solve(Csk[9:,9:],np.ones(9)); w2/=w2.sum()
            x,e=xfit(S-V[:18],d,Csk+Cb); x2,e2=xfit(S-V[:18],d,Csk+Ch); a=xfit((S-V[:18])[:9],d[:9],(Csk+Ch)[:9,:9]); p=xfit((S-V[:18])[9:],d[9:],(Csk+Ch)[9:,9:])
            print('%-34s %-15s cells x %.2f+-%.2f %-12s | galaxies redrawn x %.2f+-%.2f speeds %.2f+-%.2f places %.2f+-%.2f | mean y sky %+.3f line %+.3f Simba %+.3f | mean p sky %+.3f line %+.3f Simba %+.3f'%(lab,nm,x,e,word(x,e),x2,e2,*a,*p,w@V[:9],w@Z[None][:9],w@S[:9],w2@V[9:18],w2@Z[None][9:],w2@S[9:]),flush=True)
    with_edge(r0,r1,go)
if which=='edge':
    print('net company inside 150 kpc over inside 500 kpc, red galaxies (blue) of the three star-mass classes; and net company of reds within 500 kpc')
    for q,(n,*_) in enumerate(SAMPLES):
        t=skt[n,.15]; tb=[('sky',make_tab(t['hm'],t['blue'],t['pi'],t['R'],t['dv'],t['w'])),('first simulation, own colours, 2 Mpc',tab_of(Bu[q],colour(Bu,um.ssfr)[q],2.)),('Simba g-r, 2 Mpc',tab_of(Bs[q],colour(Bs,-si.gr)[q],2.))]
        for lab,x in tb:
            o=numbers(x,full=True)[4][0]; print('   %-5s %-38s red %s blue %s | company red %s blue %s'%(n,lab,np.round(o[1][1]/o[1][0],2),np.round((o[0][1]/o[0][0])[:3],2),np.round(o[1][0],2),np.round(o[0][0][:3],2)))
    compare('as in the rules',.15,Bu,Bs); compare('nothing inside 80 kpc, zone to 200',.15,Bu,Bs,80,200.); compare('nothing inside 120 kpc, zone to 250',.15,Bu,Bs,120,250.)
else:
    iso=float(which); compare('margin %.1f dex in all three'%iso,iso,build(um,sky,nkeep=1,iso=iso),build(si,sky,nkeep=4,iso=iso))
