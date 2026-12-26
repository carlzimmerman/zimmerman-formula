# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
# the page's own chi-square (two speed classes, real and sky errors added), for: page's halo row, page's no-halo row, ordinary halos with the measured own motion
import math
r=((.556,.011),(.773,.024))
def c(s,es,f,ef): return ((r[0][0]-s)/math.hypot(r[0][1],es))**2+((r[1][0]-f)/math.hypot(r[1][1],ef))**2
T={'UM halo, still (page)':(.551,.007,.686,.015),'UM no halo (page)':(.568,.007,.720,.014),'UM halo + own 0.22 (mine)':(.5605,.007,.7078,.015),'UM halo + own 0.30 (mine)':(.5669,.007,.7173,.015),
   'TNG cores halo, still (page)':(.537,.009,.691,.021),'TNG cores no halo (page)':(.572,.009,.740,.018),'TNG cores + own 0.22, z .18 (mine)':(.5515,.009,.7023,.021),'TNG cores + own 0.30, z .18 (mine)':(.5610,.009,.7122,.021),'TNG cores + own 0.30, z .27 (mine)':(.5608,.009,.6994,.021)}
for k,v in T.items(): print('%-36s chi2 %.1f'%(k,c(*v)))
