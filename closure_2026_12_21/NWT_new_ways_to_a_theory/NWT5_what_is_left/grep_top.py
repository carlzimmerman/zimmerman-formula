import subprocess,re
from concurrent.futures import ThreadPoolExecutor as T
import os; R=os.path.abspath(os.path.dirname(os.path.abspath(__file__))+'/../../..')
P=['closure_*.md','campaign_fresh_gravity*.md','rebuild_2026_10_22*.md','real_research*.md']
K={'three potentials':'TRIMOND|tri-?potential|three[- ]potential|GQUMOND|generali[sz]ed QUMOND',
'preferred-frame nonlocal':'Deffayet.{0,25}(Esposito|Woodard)|preferred[- ]frame (nonlocal|non-local)|(nonlocal|non-local|inverse d.Alembert|box\\^-1).{0,60}(preferred|rest) frame|DEW[ -]?2011',
'Berwald':'Berwald|Chang[- ]Li|Finsler.{0,40}(field equation|MOND)',
'two-function split':'split[- ]field|two response functions|second response function|Q\\(Y_r',
'count-keyed separate cold field':'(separate|own|second) (cold|dust) (field|component|sector).{0,120}(stream|count|crossing|caustic)|(stream|count|crossing|caustic).{0,120}(separate|own|second) (cold|dust) (field|component|sector)',
'field-switched length, baryon source':'SHO25|model A.{0,40}baryons only|field-switched (length|filter)'}
def f(k):
    o=subprocess.run(['git','grep','-ilE',K[k],'--']+P,cwd=R,capture_output=True,text=True).stdout.split()
    return k,sorted(x for x in o if 'NWT_new' not in x)
with T(6) as e:
    for k,v in e.map(f,K):
        print('==',k,'| files',len(v)); [print('  ',x) for x in v]
