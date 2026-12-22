# Lead's check of SYN2. Part 1: the word from JOINT_TABLE.tsv. Part 2: super spirals from Ogle's own table on disk, point mass, no use of the lane's code.
import sys, math, os, statistics as st
here=os.path.dirname(os.path.abspath(__file__)); mut='MUT' in sys.argv
G,Ms,kpc=6.674e-11,1.989e30,3.0857e19
rows=[l.rstrip('\n').split('\t') for l in open(os.path.join(here,'..','JOINT_TABLE.tsv')) if not l.startswith('#')][1:]
grp={'canonical':(.322,.056),'alt':(.294,.055)}
law=lambda gN,a0:.5*gN+math.sqrt(.25*gN*gN+a0*gN)
bad=0
for foot,a0 in (('canonical',9.3603e-11),('alt',1.1312e-10)):
    d=[(float(r[3]),float(r[4]),r[1],r[2]) for r in rows if r[0]==foot and r[1].startswith('disc') and float(r[3])>240]
    D=[x[1] for x in d]
    if mut: m0=st.mean(D); D=[x-m0 for x in D]
    m=st.mean(D); e=st.stdev(D)/math.sqrt(len(D)); g,ge=grp[foot]; z=(g-m)/math.hypot(e,ge)
    w='DISCS LEAVE IT TOO' if m>3*e else 'DISCS KEEP THE LAW' if abs(m)<2*e and z>3 else 'UNDECIDED'
    print(foot,'n',len(d),'above 270:',sum(x[0]>270 for x in d),'mean %+.3f +- %.3f; %.1f sigma from 0; %.1f below groups; %s; fastest %.0f km/s'%(m,e,m/e,z,w,max(x[0] for x in d)))
    bad|= w!={'canonical':'DISCS LEAVE IT TOO','alt':'UNDECIDED'}[foot]
    gN=G*5.11e11*Ms/(30.7*kpc)**2; print('   UGC 12591 by hand: D = %+.3f'%math.log10((436e3)**2/(30.7*kpc)/law(gN,a0)), [x[1] for x in d if '12591' in x[3]])
    f=os.path.join(here,'../../../..','real_research/data/ogle2019_super_spirals.tsv'); L=[l.rstrip('\n').split('\t') for l in open(f) if not l.startswith('#')]
    h=L[0]; ix={k:i for i,k in enumerate(h)}
    if foot=='canonical': print('   columns',h)
    try:
        q=[]
        for r in L[1:]:
            M=10**float(r[ix['logMstars']])+10**float(r[ix['logMgas']]); R=float(r[ix['r_kpc']])*kpc; v=float(r[ix['vmax']])*1e3
            V=(G*M*Ms*a0)**.25/1e3
            if V>240: q.append(math.log10(v*v/R/law(G*M*Ms/R**2,a0)))
        print('   Ogle table alone, point mass, Ogle speeds: n %d mean %+.3f +- %.3f'%(len(q),st.mean(q),st.stdev(q)/math.sqrt(len(q))))
    except KeyError as k: print('   column name differs:',k)
sys.exit(1 if bad else 0)
