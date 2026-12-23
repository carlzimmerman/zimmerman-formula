# rows and probes of galaxies
g() { python3 galrun.py "$@"; }
g big 2 250 2 3e11
g j02 2 250 2 1e9,1e11 j=.2
g twice 2 250 2 1e9 n=5000
g tau 2 250 1.5,3 1e9,1e11
g sc 2 200 2 1e11
g sc 2 300 2 1e11
g sc 2 150 2 1e11
g sc 2 100 2 1e11
g big8 2 250 2 3e11 rh=8
g bigsc11 2 250 2 3e11 rh=26.6
