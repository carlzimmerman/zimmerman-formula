#!/usr/bin/env python3
"""DR4 harvest: arXiv papers (from people, not ESA's own DR4 release papers) that use Gaia DR4
for dynamics / gravity, published after 2026-11-20 (release was 2026-12-02).
Read-only arXiv API queries; no data download. Output: dr4_harvest.json / dr4_harvest.out."""
import json, os, time, urllib.parse, urllib.request, xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
NS = {'a': 'http://www.w3.org/2005/Atom'}
CUT = "2026-11-20"
QUERIES = ['abs:"Gaia DR4"', 'abs:"Gaia DR4" AND abs:MOND', 'abs:"Gaia DR4" AND abs:"wide binary"',
           'abs:"Gaia DR4" AND abs:"rotation curve"', 'abs:"Gaia DR4" AND abs:"dark matter"',
           'abs:"Gaia DR4" AND abs:"local group"', 'abs:"Gaia DR4" AND abs:pulsar',
           'abs:"Gaia DR4" AND abs:"globular cluster"', 'abs:"Gaia DR4" AND abs:"stream"',
           'abs:"Gaia DR4" AND abs:"dwarf galaxy"', 'abs:"Gaia DR4" AND abs:potential',
           'abs:"Gaia DR4" AND abs:vertical', 'abs:"Gaia DR4" AND abs:acceleration',
           'abs:"Gaia DR4" AND abs:"Milky Way mass"', 'abs:"wide binary" AND abs:MOND']
KW = ["dynamic", "grav", "mond", "accel", "velocit", "rotation", "binary", "halo", "mass", "dwarf",
      "stream", "cluster", "milky way", "orbit", "dark matter", "kinematic", "potential", "vertical", "pulsar"]


def q(query, n=60):
    url = ("https://export.arxiv.org/api/query?search_query=" + urllib.parse.quote(query) +
           f"&sortBy=submittedDate&sortOrder=descending&max_results={n}")
    for attempt in (1, 2, 3):
        try:
            data = urllib.request.urlopen(url, timeout=90).read()
            break
        except Exception:
            time.sleep(5)
    root = ET.fromstring(data)
    out = []
    for e in root.findall('a:entry', NS):
        out.append(dict(id=e.find('a:id', NS).text.split('/abs/')[-1],
                        date=e.find('a:published', NS).text[:10],
                        title=' '.join(e.find('a:title', NS).text.split()),
                        summary=' '.join(e.find('a:summary', NS).text.split())))
    return out

seen = {}
for query in QUERIES:
    for ent in q(query):
        if ent['date'] < CUT: continue
        seen.setdefault(ent['id'], ent)
    time.sleep(3)

allp = sorted(seen.values(), key=lambda z: (z['date'], z['id']), reverse=True)
collab = [e for e in allp if e['title'].startswith('Gaia Data Release 4')]
people = [e for e in allp if not e['title'].startswith('Gaia Data Release 4')]
rel = [e for e in people if any(k in (e['title'] + ' ' + e['summary']).lower() for k in KW)]
LOG = []
def P(*a): LOG.append(' '.join(str(x) for x in a)); print(LOG[-1], flush=True)

P(f"DR4 harvest: {len(allp)} unique arXiv entries since {CUT} matched the 15 queries; "
  f"{len(collab)} are ESA/Gaia-Collaboration 'Gaia Data Release 4 ...' papers; {len(people)} are from people; "
  f"{len(rel)} of those pass the dynamics/gravity keyword filter.")
P("\n== From people, dynamics/gravity-relevant (date, id, title) ==")
for e in rel:
    P(f"{e['date']}  {e['id']:<13} {e['title'][:150]}")
P("\n== Excluded from 'from people': collaboration DR4 papers ==")
for e in collab:
    P(f"{e['date']}  {e['id']:<13} {e['title'][:150]}")

json.dump(dict(cutoff=CUT, queries=QUERIES, n_all=len(allp), collab=collab, people_rel=rel,
               people_other=[e for e in people if e not in rel]),
          open(os.path.join(HERE, 'dr4_harvest.json'), 'w'), indent=1)
open(os.path.join(HERE, 'dr4_harvest.out'), 'w').write('\n'.join(LOG) + '\n')
