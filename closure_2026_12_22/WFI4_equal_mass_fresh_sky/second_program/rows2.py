from run import *
ROWS=[('55 of 100 close pairs lost, none elsewhere',dict(anyloss=0.)),('lost anywhere 0.10, no close pairs',dict(close=0.)),('A1 masses, first numbers and losses',None),('first masses, A1 numbers and losses',None)]
if __name__=='__main__':
    D=loadsky(); out={}
    with get_context('spawn').Pool(3) as pool:
        for nm,k in ROWS:
            print('##',nm)
            if k is not None: out[nm]=analyse(1,cfg1(**k),pool,D,verbose=False)
            elif nm.startswith('A1'):
                D2=dict(D); D2['lm']=D['lm1']; out[nm]=analyse(1,cfg(),pool,D2,verbose=False)
            else: D2=dict(D); D2['lm1']=D['lm']; out[nm]=analyse(1,cfg1(),pool,D2,verbose=False)
            pickle.dump(out,open('rows_extra.pkl','wb'))
