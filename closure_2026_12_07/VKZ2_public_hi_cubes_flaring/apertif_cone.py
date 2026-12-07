import sys, urllib.parse, urllib.request
pos = [l.split('\t') for l in open(sys.argv[1]) if l[:1].isdigit()]
want = set(sys.argv[2].split(','))
for p in pos:
    name = p[2].strip()
    if name not in want: continue
    ra, de = float(p[0]), float(p[1])
    for dr in ('apertif_dr1', 'apertif_dr2'):
        q = (f"SELECT obsid, beam_number, freqmin, freqmax, n_channels, accsize, cube_qual, sigma, embargo FROM {dr}.spectral_cubes "
             f"WHERE 1=CONTAINS(POINT('ICRS',{ra},{de}), CIRCLE('ICRS',centeralpha,centerdelta,0.5)) AND freqmax > 1415")
        data = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q)).encode()
        r = urllib.request.urlopen('https://vo.astron.nl/tap/sync', data, timeout=90).read().decode()
        lines = r.strip().splitlines()
        print(name, dr, len(lines) - 1, '|', ' || '.join(lines[1:4]))
