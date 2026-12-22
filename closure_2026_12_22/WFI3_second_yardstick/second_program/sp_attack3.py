"""WFI3 second program, attack (g): boxes of Simba's size cut out of UniverseMachine, run through the same comparison."""
from sp_attack_common import *
um=load_um(C); cf=C+'/bu.pkl'
if os.path.exists(cf): Bu=pickle.load(open(cf,'rb'))
else: Bu=build(um,sky,nkeep=2); pickle.dump(Bu,open(cf,'wb'))
Lb=147.0588; step=um.L/3; rng=np.random.default_rng(17); H=halo_score(um,Bu,rng); xsim=float(sys.argv[2]) if len(sys.argv)>2 else None
def cut(b,o):
    p=np.mod(um.pos[b['g']]-o,um.L); k=(p<Lb).all(1); kp=k[b['pi']]; new=np.cumsum(k)-1
    return dict(m=b['m'],g=b['g'][k],pi=new[b['pi'][kp]],R=b['R'][kp],dv=b['dv'][kp],dz=b['dz'][kp])
class Box: pass
OUT={}
for lab in ('light halos','own colours','random'):
    X=[];SS=[];ER=[];RR=[]
    for q in range(27):
        o=np.array([q//9,q//3%3,q%3])*step; b=[cut(x,o) for x in Bu]
        L=link_labels(um,Bu,sky,rng,STEPS[ib],H) if lab=='light halos' else colour(Bu,um.ssfr if lab=='own colours' else rng.random(len(um.m)))
        s=Box(); s.pos=np.mod(um.pos-o,um.L); s.L=Lb
        a=row('',s,b,L,quiet=True,nd=100); X.append((a['x'],a['e'])); SS.append(a['S']); ER.append(np.sqrt(np.diag(a['Cb']))); RR.append(a['V'][18:])
    X=np.array(X); SS=np.array(SS); ER=np.array(ER); OUT[lab]=(X,SS,ER,np.array(RR)); wd=[word(*x) for x in X]
    print('\n%s, 27 boxes of 147 Mpc: x mean %.2f, scatter %.2f, own error %.2f, range %.2f to %.2f'%(lab,X[:,0].mean(),X[:,0].std(ddof=1),X[:,1].mean(),X[:,0].min(),X[:,0].max()),{w:wd.count(w) for w in set(wd)})
    print('  mean y',F(SS[:,:9].mean(0)),' p',F(SS[:,9:].mean(0)),'\n  line y',F(Lf[:9]),' p',F(Lf[9:])); print('  scatter between boxes over the cells\' own error: speeds %.2f, places %.2f'%((SS.std(0,ddof=1)/ER.mean(0))[:9].mean(),(SS.std(0,ddof=1)/ER.mean(0))[9:].mean()),' scatter y',F(SS.std(0,ddof=1)[:9]),'p',F(SS.std(0,ddof=1)[9:]))
    my=[W(x[:9],Cs[:9,:9])[0] for x in SS]; mp=[W(x[9:],Cs[9:,9:])[0] for x in SS]; print('  mean speed offset of a box %+.3f, scatter %.3f; mean place %+.3f, scatter %.3f; ln company %+.2f, scatter %.2f'%(np.mean(my),np.std(my,ddof=1),np.mean(mp),np.std(mp,ddof=1),OUT[lab][3].mean(),OUT[lab][3].mean(1).std(ddof=1)))
    if xsim is not None: print('  boxes with x at or below Simba\'s %.2f: %d of 27; at or above: %d'%(xsim,(X[:,0]<=xsim).sum(),(X[:,0]>=xsim).sum()))
pickle.dump(OUT,open(C+'/boxes.pkl','wb'))
