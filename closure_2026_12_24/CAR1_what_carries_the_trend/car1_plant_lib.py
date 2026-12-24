"""CAR1: root of a spread matrix, small negative parts set to zero. CAR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import numpy as np
def root(S): w, v = np.linalg.eigh((S + S.T) / 2); return v * np.sqrt(np.maximum(w, 0))
