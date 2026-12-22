#!/usr/bin/env python3
# NWT5 solver: plain enumeration of the frozen choices against PREMISES.tsv. nwt5.py [--mutate]
import os,sys,json,itertools
from collections import Counter,defaultdict
here=os.path.dirname(os.path.abspath(__file__)); MUT='--mutate' in sys.argv
OUT=os.path.join(here,'nwt5_MUTATE' if MUT else 'nwt5'); L=[]
def p(*a):
    s=' '.join(str(x) for x in a); print(s); L.append(s)
AX=['PULL','FIELD','FRAME','SCREEN','COLD','SRC','KEY','STAB']
GATES=['G0','G1','G2','G3','G4','G5','G6','G7','G8','G9','G10','G11','G12','G13','G14','G15','G16']
MGF=['AQ','SPLIT','TRI','VEC','BIM','NLR','NLP','NLC','FQ','PAL','FINS','FINB','RESP','PHON']
FR=['LI','SUBU','SUBC','SUP','NOWAVE']; SCR=['NO','SHARP','LENS','LENL','SELF','FLD','MOT']
KEYS=['DUST','RULE','CONK','ACC','EXP','DEN','DEP','BAND','TIME','CNT']; COLD=['N','SEP','CLK','CRE','OPN','PART']
def colds(pull,frame):
    for c in COLD:
        if c=='N':
            if pull!='HALO': yield ('N','-','-')
            continue
        if c=='CLK' and frame not in('SUBU','SUBC','SUP'): continue
        for s in (['TOT','BAR'] if pull not in('HALO','NONE') else ['-']):
            for k in (['DUST'] if c=='PART' else KEYS): yield (c,s,k)
def cells():
    for f in MGF:
        fr=FR if f in('AQ','SPLIT','TRI') else FR[1:] if f in('VEC','NLP') else ['LI']
        for r in fr:
            for s in SCR:
                for c in colds('MG',r):
                    for st in (['0','LAM','HP'] if s=='FLD' and r in('SUBU','SUBC','SUP') else ['-']):
                        yield ('MG',f,r,s)+c+(st,)
    for u in('MI','MIL','MIX'):
        for f in('LOC','FIXK','STATEK'):
            for r in('LI','SUP'):
                for s in('NO','SHARP','MOT'):
                    for c in colds(u,r): yield (u,f,r,s)+c+('-',)
    for u in('HALO','NONE'):
        for r in('LI','SUP'):
            for c in colds(u,r):
                if r=='SUP' and c[0]!='CLK': continue      # W5
                yield (u,'-',r,'-')+c+('-',)
CELLS=list(cells()); assert len(set(CELLS))==len(CELLS)
def rows():
    out=[]
    for ln in open(os.path.join(here,'PREMISES.tsv'),encoding='utf8').read().split('\n')[1:]:
        if not ln: continue
        i,t,pl,sc,src,c,e=ln.split('\t'); cond=[]
        for x in c.split(';'):
            a,v=x.split('='); assert a in AX,(i,a); cond.append((AX.index(a),set(v.split(','))))
        kind='X' if e=='X' else 'M' if t=='M' else 'F'
        g=[] if e=='X' else e.replace('F ','').split(','); assert all(z in GATES for z in g),(i,g)
        out.append(dict(id=i,t=t,kind=kind,g=frozenset(g),cond=cond,plain=pl,src=src))
    return out
P=rows()
if MUT:
    P=[r for r in P if r['id']!='T13']
    for r in P:
        if r['id']=='T01': r['kind']='M'; r['g']=frozenset(['G0'])
HIT={}
for r in P: HIT[r['id']]=[n for n,c in enumerate(CELLS) if all(c[a] in v for a,v in r['cond'])]
for r in P: assert HIT[r['id']],r['id']                # every row must touch at least one cell
def run(ids):
    X=[0]*len(CELLS); F=[defaultdict(int) for _ in CELLS]
    for r in P:
        if r['id'] not in ids: continue
        for n in HIT[r['id']]:
            if r['kind']=='X': X[n]+=1
            elif r['kind']=='F':
                for g in r['g']: F[n][g]+=1
    return X,F
M=[set() for _ in CELLS]
for r in P:
    if r['kind']=='M':
        for n in HIT[r['id']]: M[n]|=r['g']
idA={r['id'] for r in P if r['t'] in 'TC' and r['kind']!='M'}; idB=idA|{r['id'] for r in P if r['t']=='S'}; idU={r['id'] for r in P if r['t']=='U'}
RES={'cells':len(CELLS)}; IDX={c:n for n,c in enumerate(CELLS)}
FB=('MG','AQ','SUP','LENL','CLK','TOT','RULE','-'); LC=('NONE','-','LI','-','PART','-','DUST','-')
p('NWT5 solver%s. Well-formed cells: %d. Rows: %d (%s)'%(' MUTATE' if MUT else '',len(CELLS),len(P),', '.join('%s %d'%x for x in sorted(Counter(r['t'] for r in P).items()))))
STATE={}
for nm,ids in(('A',idA),('B',idB)):
    X,F=run(ids); STATE[nm]=(X,F); sv=[n for n in range(len(CELLS)) if not X[n]]
    h=Counter(len(F[n]) for n in sv)
    p('\nRun %s: excluded %d, survive %d; survivors by number of forced fails: %s'%(nm,len(CELLS)-len(sv),len(sv),dict(sorted(h.items()))))
    p('  short list (3 or fewer, fewer than form B): %d'%sum(v for k,v in h.items() if k<=3))
    p('  survivors by PULL: %s'%dict(Counter(CELLS[n][0] for n in sv)))
    u=set(z for r in P if r['id'] in idU for z in HIT[r['id']]); p('  of the survivors, also removed if the ultraviolet premise is granted: %d'%sum(n in u for n in sv))
    RES[nm]=dict(excluded=len(CELLS)-len(sv),survive=len(sv),by_fails=dict(sorted(h.items())),short=sum(v for k,v in h.items() if k<=3),uv=sum(n in u for n in sv))
ok=True
for nm,c,want in(('form B',FB,{'G0','G2','G10','G11'}),('LCDM',LC,{'G2','G7','G10','G11'})):
    for r in 'AB':
        X,F=STATE[r]; got=set(F[IDX[c]]); good=not X[IDX[c]] and (got==want if r=='B' else got<=want); ok&=good
        p('Control %s run %s: excluded=%s forced=%s %s'%(nm,r,bool(X[IDX[c]]),sorted(got),'OK' if good else 'FAILS'))
RES['controls_ok']=ok
# leave one out
def loo(ids,st):
    X,F=st; res=[]
    for r in P:
        if r['id'] not in ids: continue
        new=ent=chg=0; b=HIT[r['id']]
        for n in b:
            if r['kind']=='X':
                if X[n]==1:
                    new+=1; ent+=len(F[n])<=3
            else:
                rest=len(F[n])-sum(F[n][g]==1 for g in r['g'])
                if rest!=len(F[n]) and not X[n]: chg+=1; ent+=(rest<=3<len(F[n]))
        res.append((new+ent,chg,r['id'],new,ent,r['t'],r['plain'],r['src']))
    return sorted(res,key=lambda z:(-z[0],-z[1],z[2]))
for nm,ids in(('A',idA),('B',idB)):
    t=loo(ids,STATE[nm]); RES['loo'+nm]=[dict(id=z[2],weight=z[0],newly_allowed=z[3],enter_short=z[4],changed=z[1],type=z[5]) for z in t]
    p('\nLeave-one-out, run %s (weight = newly allowed + entering the short list; then cells changed)'%nm)
    for z in t[:10]: p('  %s %s weight %5d (new %d, short %d), changed %d : %s'%(z[2],z[5],z[0],z[3],z[4],z[1],z[6]))
    p('  rows with zero weight and no change: %s'%[z[2] for z in t if z[0]==0 and z[1]==0])
# ranking
NUM=dict(SCREEN=dict(SHARP=1,LENS=1,LENL=1,SELF=1,MOT=1,FLD=3),FIELD=dict(SPLIT=2,TRI=1,NLR=1,NLP=1,FQ=1,FINB=1,RESP=1,STATEK=1),PULL=dict(MIL=1,MIX=1),
 KEY=dict(CONK=1,ACC=1,EXP=1,DEN=1,DEP=1,TIME=1,CNT=1,BAND=2,RULE=1),STAB=dict(LAM=1,HP=2),FRAME=dict(SUBC=1,SUP=1),COLD=dict(OPN=1,CRE=1))
def num(c):
    n=(c[0]!='NONE')+(c[4]!='N')
    return n+sum(NUM[a].get(v,0) for a,v in zip(AX,c) if a in NUM)
X,F=STATE['B']; sv=[n for n in range(len(CELLS)) if not X[n]]
def key(n): return (len(F[n]),num(CELLS[n]),-len(M[n]-set(F[n])),n)
seen={}; 
for n in sorted(sv,key=key): seen.setdefault((CELLS[n][0],CELLS[n][1],CELLS[n][4],CELLS[n][6]),n)
gr=sorted(seen.values(),key=key); RES['groups']=len(gr); RES['ranking']=[]
p('\nRun B: best cell per (PULL, FIELD, COLD, KEY) group; %d groups survive, %d with 3 or fewer forced fails'%(len(gr),sum(len(F[n])<=3 for n in gr)))
def show(n):
    c=CELLS[n]; f=sorted(F[n],key=GATES.index); m=sorted(M[n]-set(F[n]),key=GATES.index); o=[g for g in GATES if g not in f and g not in m]
    return dict(cell=c,forced=f,met=m,open=o,numbers=num(c))
def line(d,extra=''):
    p('  %-44s fails %-12s met %-30s numbers %d open %2d %s'%(' '.join(d['cell']),','.join(d['forced']) or 'none',','.join(d['met']) or 'none',d['numbers'],len(d['open']),extra))
RES['ranking']=[show(n) for n in gr]
p('\nFrozen order, one line per (PULL, FIELD, COLD); other keys that tie on fails are listed')
fam={}
for n in gr: fam.setdefault((CELLS[n][0],CELLS[n][1],CELLS[n][4]),[]).append(n)
for k,v in sorted(fam.items(),key=lambda z:key(z[1][0]))[:45]:
    line(show(v[0]),'other keys: '+','.join(CELLS[n][6] for n in v[1:] if len(F[n])==len(F[v[0]])))
p('\nInformation, not the frozen order: groups with most gates already met by some member (fewest fails plus open)')
for n in sorted({sorted([m for m in sv if (CELLS[m][0],CELLS[m][1],CELLS[m][4],CELLS[m][6])==k],key=lambda m:(len(F[m])+len([g for g in GATES if g not in F[m] and g not in M[m]]),len(F[m]),num(CELLS[m]),m))[0] for k in seen},key=lambda m:(len(F[m])+len([g for g in GATES if g not in F[m] and g not in M[m]]),len(F[m]),num(CELLS[m]),m))[:16]: line(show(n))
# per-value survival: which choices have no survivor on the short list
p('\nRun B, smallest number of forced fails by value of each choice')
for a in range(8):
    d={}
    for n in sv: d[CELLS[n][a]]=min(d.get(CELLS[n][a],99),len(F[n]))
    al=sorted({c[a] for c in CELLS}); p('  %-6s %s'%(AX[a],', '.join('%s:%s'%(v,d.get(v,'excluded')) for v in al)))
bad=not ok
if MUT:
    b=json.load(open(os.path.join(here,'nwt5.json'))); ch=[k for k in('A','B') if b[k]!=json.loads(json.dumps(RES[k]))]
    p('\nMUTATE: dropped T13, flipped T01. Changed runs: %s'%ch); bad=True if ch else False
    if not ch: p('MUTATE DID NOT BITE')
json.dump(RES,open(OUT+'.json','w'),indent=0,default=list); open(OUT+'.out','w').write('\n'.join(L)+'\n')
sys.exit(1 if bad else 0)
