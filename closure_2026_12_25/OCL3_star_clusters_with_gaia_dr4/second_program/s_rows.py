"""Rows (FRESH small), and word 2."""
from s_read import *
c0=clusters(); S0=stars(c0,True)
def row(name,c=c0,mask=None,nmin=20,fm=1.,part='across',star=False):
    c,s,J,Z=prepare(c,mask,nmin,part=part,s=S0[S0.id.isin(c.id)]); S,_,lw=slopes(c,J,0); t=''
    for a in T.A0:
        p,N,D=fitA(c,J,a,fm=fm); N,D=pred(c,a,fm=fm); b=J.boot(D[:,None],N,p,25,np.random.default_rng(1))[:,0].std(); A=p[0]
        g=lambda **k:J.fit(pred(c,a,**k)[1][:,None],pred(c,a,**k)[0],p0=p)[0]
        e=np.sqrt(b**2+((g(fm=fm*10**.1)-g(fm=fm*10**-.1))/2)**2+((g(fm=fm,fr=10**.1)-g(fm=fm,fr=10**-.1))/2)**2+.02**2)
        k=(.95-A)/e; t+=f' | {a[:5]} A {A:.3f} e {e:.3f} below 0.95 by {k:.1f} e'+(' FRAGILE' if star and k<2 else '')
    h,eh=shp(c,Z,lw)
    print(f"{'*' if star else ' '} {name:34s} n {len(c):4d} stars {len(s):6d} width {10**S[0]:.3f}{t} | shape {h:.2f}+-{eh:.2f} size slope {S[2]:+.2f} dbl {share(p):.2f}",flush=True)
med=lambda s,q:s.groupby('id')[q].transform('median')
age=c0.logAge50
if __name__=='__main__':
    row('as read'); row('errors below 0.05',mask=lambda s:s.ev<.05,star=1); row('errors below 0.10',mask=lambda s:s.ev<.10,star=1)
    row('nearer than 1.4 kpc',c0[c0.d<1.4],star=1); row('beyond 1.4 kpc',c0[c0.d>=1.4],star=1)
    row('older than 100 Myr',c0[age>8],star=1); row('younger than 30 Myr',c0[age<np.log10(3e7)])
    row('a quarter of the mass',fm=.25,star=1); row('half the mass',fm=.5)
    row('membership above one half',mask=lambda s:s.probability>.5,star=1)
    row('brighter half',mask=lambda s:s.phot_g_mean_mag<=med(s,'phot_g_mean_mag'),nmin=10,star=1); row('fainter half',mask=lambda s:s.phot_g_mean_mag>med(s,'phot_g_mean_mag'),nmin=10,star=1)
    row('inner half',mask=lambda s:s.Rpc<=med(s,'Rpc'),nmin=10); row('outer half',mask=lambda s:s.Rpc>med(s,'Rpc'),nmin=10)
    row('part along the motion',part='along')
    # word 2: listed spreads, new over old
    import s_sample as Q
    m=Q.match(); m=m[(m.distance_50.between(1500,3000))&(m.dist50.between(1500,3000))&(m.N<=250)&(abs(m.Z)<150)]
    new=np.sqrt((m.pmra_std**2+m.pmdec_std**2)/2); od=np.sqrt((m.s_pmRA**2+m.s_pmDE**2)/2); x=np.log10(new/od); x=x[np.isfinite(x)].values
    b=np.random.default_rng(2); er=np.std([np.median(b.choice(x,len(x))) for _ in range(500)])
    print(f'WORD 2: {len(x)} clusters, middle log(new/old) {np.median(x):+.4f} +- {er:.4f}; median new {np.median(new):.4f} old {np.median(od):.4f} mas/yr')
