"""AFTER THE READING, exploratory, no word rests on it. How wrong must the listed masses be for a made-up Newton-and-tide sky to show the pattern of the real one? True mass = listed mass times an error. python3 -B -W ignore after_wrong_masses.py <dex mass> <dex size> <seed>"""
# after the reading: how wrong must the listed masses be for a made-up tide sky to show the real sky's pattern? python3 masserr.py <dex mass> <dex size> <seed> [strays share in poor clusters]
import sys; import os; LANE=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); sys.path.insert(0,LANE); D=LANE
sm,sr,seed=float(sys.argv[1]),float(sys.argv[2]),sys.argv[3]; sys.argv=['x','fake','tide',seed]
s=open(D+'/tid1_read.py').read(); s=s[:s.index('OLD = lambda U')].replace('g.normal(0, .1)','g.normal(0, SM)').replace('g.normal(0, .07)','g.normal(0, SR)'); SM,SR=sm,sr
exec(s); OLD=lambda U:(U.age>8)&(U.NJ<=250); U,o=get(OLD); t0=test(U,o); s_,ds=t0.slopes(20); v=t0.rivals(); b0=v["Newton and tide (none)"][0]; M=U.M.values
def bb(k): i=np.flatnonzero(k); return test(U.iloc[i].reset_index(drop=True),[o[j] for j in i]).B()[0]
print("mass wrong by %.2f dex, size %.2f, seed %s: B %+.3f | slopes mass %+.2f+-%.2f size %+.2f distance %+.2f | steady speed %+.1f, Newton x number %+.1f, law smaller a0 %+.1f | B by mass <160 %+.2f, 160-600 %+.2f, >600 %+.2f"%(sm,sr,seed,t0.B()[0],s_[0],ds[0],s_[1],s_[2],v["Newton and a steady speed"][0]-b0,v["Newton x number"][0]-b0,v["law with smaller a0"][0]-b0,bb(M<160),bb((M>=160)&(M<600)),bb(M>=600)),flush=True)
