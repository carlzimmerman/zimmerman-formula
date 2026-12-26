import hashlib, json, os, time
H = os.path.dirname(os.path.abspath(__file__)); F = ['RULES_B.md', 'q1_kept.py', 'ripples.py', 'flat.py', 'spin_b.c', 'flat_b_build.py', 'flat_b.c', 'start_b.c', 'flat_b_run.py', 'inherit.py', 'drives.py']
json.dump({'sealed': time.strftime('%Y-%m-%d %H:%M:%S'), 'note': 'before the final numbers of Q2 and Q4; Q1 and Q3 checks had been run', 'sha256': {f: hashlib.sha256(open(H+'/'+f, 'rb').read()).hexdigest() for f in F}}, open(H+'/SEAL.json', 'w'), indent=1)
