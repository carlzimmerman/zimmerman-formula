import pandas as pd, numpy as np, os
X='REPO/_external_data/'
s=pd.read_csv(X+'dtf1_desi_tf/sga.csv',low_memory=False)
print(len(s)); print(s.dtypes); 
s.to_pickle('sga.pkl')
f=pd.read_csv(X+'fashi_dr2_2026_10_18/fashi_dr2.csv'); f.to_pickle('fashi.pkl')
a=pd.read_csv(X+'fashi_dr2_2026_10_18/fashi_alfalfa.csv'); a.to_pickle('fa.pkl')
print(f.describe().T.to_string()); print(s.describe().T.to_string())
