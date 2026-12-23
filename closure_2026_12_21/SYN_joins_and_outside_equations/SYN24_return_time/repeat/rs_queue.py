"""python3 -B rs_queue.py LOGDIR row row ...   row = footing:tau:reading:D:vt ; runs the searches one after the other"""
import sys,os,subprocess
H=os.path.dirname(os.path.abspath(__file__))
for r in sys.argv[2:]:
    a=r.split(":"); subprocess.run([sys.executable,"-B",H+"/rs_search.py"]+a,stdout=open(f"{sys.argv[1]}/{a[0]}_{a[1]}_{a[2]}.log","a"),stderr=subprocess.STDOUT)
