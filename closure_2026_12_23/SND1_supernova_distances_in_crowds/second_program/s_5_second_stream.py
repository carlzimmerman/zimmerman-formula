"""The second stream model (2M++ through zHD)."""
from s_lib import *
s = load(); L = s.dropna(subset=['rL']).reset_index(drop=True)
say('beta_2 alone, all', s, ['r2'], B=4000); say('beta_2 alone, those with r_L', L, ['r2'], B=4000)
say('r_L and r2 together', L, ['rL', 'r2'], B=4000); say('r2 and y together, all', s, ['r2', 'y'], B=4000)
say('r_L, r2 and y together', L, ['rL', 'r2', 'y'], B=4000)
