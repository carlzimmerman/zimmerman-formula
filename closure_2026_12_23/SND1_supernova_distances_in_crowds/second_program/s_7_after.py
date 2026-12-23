"""After the fact: the slope with crowding left over if a stream model is taken as fully right."""
from s_lib import *
s = load(); L = s.dropna(subset=['rL']).reset_index(drop=True)
say('t with plain redshift distances', L, ['y']); say('t with FASHI stream distances', L.assign(r=L.r-L.rL), ['y'])
say('t with 2M++ distances, same objects', L.assign(r=L.r-L.r2), ['y']); say('t with 2M++ distances, all', s.assign(r=s.r-s.r2), ['y'])
