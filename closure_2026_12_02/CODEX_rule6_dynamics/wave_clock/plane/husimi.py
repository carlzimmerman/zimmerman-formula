"""Recover candidate five-to-seven boundaries from the wave field without ray inputs."""
import argparse
import itertools
import json
import math

import numpy as np
from scipy import fft, signal

from experiment import AI, EPOCHS, HERE, WAVES
from solver import BOX, PI, Wave, steps

PROMINENCES = np.array([0.005, 0.02, 0.05, 0.1, 0.2])
WIDTHS = (0.5, 1., 2.)


def count_spectra(state, sigma, positions):
    n = len(state.psi)
    dx = BOX/n
    half = math.ceil(8*sigma/dx)
    offsets = np.arange(-half,half+1)*dx
    window = np.exp(-0.25*(offsets/sigma)**2)
    nfft = fft.next_fast_len(math.ceil(32*sigma/dx))
    wrapped = np.pad(state.psi,(half,half),mode="wrap")
    indices = np.rint(positions/dx).astype(int)
    assert np.max(abs(positions-indices*dx)) < 1e-12 and nfft > len(window)
    counts = np.empty((len(PROMINENCES),len(indices)),dtype=int)
    for i,index in enumerate(indices):
        segment = wrapped[index:index+len(window)]*window
        power = fft.fftshift(abs(fft.fft(segment,n=nfft))**2)
        cutoffs = PROMINENCES*np.max(power)
        _,props = signal.find_peaks(power,prominence=cutoffs[0])
        counts[:,i] = (props["prominences"][:,None] >= cutoffs).sum(axis=0)
    return counts


def detect(positions, counts):
    """All radial thresholds are determined by the observed peak counts alone."""
    # Exact five-to-seven, travelling inward, before any persistence cut.
    direct = np.flatnonzero((counts[:-1]==7) & (counts[1:]==5))
    direct_radii = ((positions[direct]+positions[direct+1])/2).tolist()[::-1]
    necessary = iter((1,3,5))
    needed = next(necessary)
    first = None
    for j in range(len(counts)-1, -1, -1):
        if needed is not None and counts[j] == needed:
            needed = next(necessary, None)
        elif needed is None and counts[j] >= 7 and j < len(counts)-1:
            first = (positions[j]+positions[j+1])/2
            break
    # Samples in runs are inclusive, and adjacent changes lie halfway between.
    runs = []
    offset = 0
    for key,group in itertools.groupby(counts):
        end = offset+sum(1 for _ in group)-1
        runs.append([int(key),offset,end])
        offset = end+1
    seven = [[float(positions[i]),float(positions[j])] for k,i,j in runs if k==7]
    widest = max(seven,key=lambda pair:pair[1]-pair[0]) if seven else None
    return dict(exact_five_to_seven_radii=direct_radii,
                first_seven_after_one_three_five=first, widest_exactly_seven=widest,
                count_range=[int(min(counts)),int(max(counts))], count_runs=runs)


def main(case):
    eps,n,dlog = WAVES[case]
    state = Wave(n,AI,eps,case!="free")
    a = AI
    positions = np.linspace(0,PI,2049)
    rows = {}
    for b in EPOCHS:
        for coeff in steps(a,b,dlog):
            state.step(*coeff)
        a=b
        if b not in (0.9,6,8,10) or (case=="free" and b in (6,8)):
            continue
        measures = []
        for factor in WIDTHS:
            sigma = factor*math.sqrt(eps)
            all_counts = count_spectra(state,sigma,positions)
            for prominence,counts in zip(PROMINENCES,all_counts):
                result = detect(positions,counts)
                coarse = detect(positions[::2],counts[::2])
                result["coarse_exact"] = coarse["exact_five_to_seven_radii"]
                result["coarse_at_least_seven"] = coarse["first_seven_after_one_three_five"]
                root = result["first_seven_after_one_three_five"]
                result["blind_aperture_mass_fraction"] = state.fraction(root) if root is not None else None
                measures.append(dict(factor=factor, sigma_x=sigma, sigma_p=eps/(2*sigma),
                                     prominence=prominence, **result))
        rows[str(b)] = measures
        print(case,b,flush=True)
    out = dict(case=case, epsilon=eps,n=n,dlog=dlog,radius_samples=2049,rows=rows)
    (HERE/("husimi_"+case+".json")).write_text(json.dumps(out,separators=(",",":"))+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=["e003","e001","e0005","free"])
    main(parser.parse_args().case)
