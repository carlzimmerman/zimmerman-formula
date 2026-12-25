"""HOD1: builds both programs into _external_data/hod1. python3 -B hod1_build.py
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.abspath(H + '/../../_external_data'); E = X + '/hod1'; os.makedirs(E, exist_ok=True)
A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}; MATTER = X + '/fds1/matter.txt'
def build():
    for n, src, more in (('flat', 'hod1.c', ['-DACCELERATE_NEW_LAPACK', '-framework', 'Accelerate']), ('round', 'hod1_round.c', [])):
        subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-ffast-math', '-w', '-o', E + '/' + n + '.new', H + '/' + src] + more + ['-lm']); os.replace(E + '/' + n + '.new', E + '/' + n)
if __name__ == '__main__': build()
