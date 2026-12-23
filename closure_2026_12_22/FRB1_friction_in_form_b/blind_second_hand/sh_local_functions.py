"""Second hand, FRB1: Chandrasekhar's speed factor."""
import numpy as np
from scipy.special import erf


def Bfun(X):
    return erf(X) - 2 * X * np.exp(-X * X) / np.sqrt(np.pi)
