"""Primary failure reason for each register row (keyword rules, first match wins; hand overrides for rows the rules read wrongly)."""
import csv, re, os
HERE = os.path.dirname(os.path.abspath(__file__))
REG = os.path.join(HERE, '..', '..', '..', 'campaign_fresh_gravity', 'CFG894_kappa_campaign_ledger', 'kappa_attempts_register.csv')
NAMES = {
 'N': 'not an attempt at a derivation (audit, data, Lean bookkeeping, kappa-blind, pending)',
 'P': 'answer put in: posit, identity, circular, tuned insertion',
 'Z': 'zero mode: the vacuum constant does not enter the law',
 'F': 'free ratio: a coupling, normalisation or initial datum stays free',
 'S': 'traded for the shape, tail, cutoff or end of the law',
 'M': 'fixed number, wrong value (mostly one odd power of pi, or a multiple of c H)',
 'C': 'menu: several equally good readings, no rule to choose',
 'H': 'hbar does not cancel: wrong by tens of orders',
 'U': 'unhealthy, wrong sign or wrong law',
 'E': 'set by surroundings, mass or epoch',
 'Q': 'integers, indices, topology: fix Lambda or nothing, never a0',
 'B': 'only an inequality, or no stationary point / no root',
 'X': 'excluded by data or by a second prediction',
}
RULES = [
 ('H', r'hbar\^|hbar-laden|^hbar|o\(hbar\)|carries hbar|planck-scale|\(hbar\)|needs? ~?3e120|1e-30|3e-61|z~1e61|wrong scale'),
 ('P', r'^void|circular|posit|identity|tautolog|restate|restatement|target|inserted|written in|relabel|convention|postulate|only because|chosen|imposed|solves for|coincidence|numerology|bookkeeping|equivalent rewrite|double-count|tied not derived|assumed|reading|translation|rewrite|hand-set|condition'),
 ('Z', r'zero mode|zero-mode|offset|invisible|constant invisible|absent from|drops out|additive|vacuum constant|disjoint|independent of|k0 free|decouples|slot|free integration|vacuum is|constant free|blind|integration constant|initial data|invariant|counterfam|counterexample'),
 ('S', r'tail|cutoff|kernel|shape|relocat|moment|y_t|filter-blind|regulator|scheme'),
 ('Q', r'quanti[sz]|integer|index|topolog|doublets|mod-z|eta |wrong slot|level|flux quanta|euler|sectors'),
 ('E', r'environment|m\^|halo|a\^-3|epoch|evolves|drifts|filling|omega-dependent|measured'),
 ('U', r'ghost|hyperbolic|unstable|instab|negative|sign|superlum|kills|wrong|not mond|no law|excludes exact|convex|incompatible|tachy|loses|lost|runaway|runs away|no mond|fails|non-unitary|kinetic|logarithmic|yukawa|quadratic'),
 ('X', r'exclud|sigma|dead|refuted|falsified|ruled'),
 ('B', r'bound|no root|no stationary|no minimum|no finite|necessary|inequalit|rolls|none exists|roots|no feature|monoton|one saddle|no consistent|causal|null'),
 ('F', r'free|trade|ratio|unselected|not selected|nonselection|no selection|unfixed|not fixed|undetermined|continuous|any kappa|unforced|not forced|no-selection|never touches|nothing forced|does not pin|overall normali|not nothing'),
]
OVR = {}
for k in 'K007 K013 K022 K023 K026 K030 K045 K097 K102 K119 K120 K123 K146 K148 K154 K160 K175 K180 K184 K191 K216 K324 K327 K171'.split(): OVR[k] = 'M'
for k in 'K232 K255 K256 K223 K282 K285'.split(): OVR[k] = 'B'
for k in 'K024 K091 K092 K111 K113 K177 K185 K195 K197 K200 K214 K221 K266 K270'.split(): OVR[k] = 'F'
for k in 'K011 K096 K115 K147 K193 K352'.split(): OVR[k] = 'F'
OVR.update(K024='F', K096='B', K115='B', K185='B', K221='B', K200='B', K214='U', K270='U', K352='P', K205='Z', K206='E', K595='U', K598='U',
  K080='Q', K140='Q', K144='F', K183='Q', K303='Q', K328='Q', K329='Q', K332='Q', K336='Q', K208='F', K622='F', K139='Q', K174='Q',
  K038='X', K240='U', K039='N', K204='H', K069='N', K119='P', K120='P', K737='P', K732='P', K734='F', K806='N', K807='N', K744='U', K746='U', K733='F', K736='E', K822='N')
for k,v in dict(K003='P',K028='F',K095='B',K124='U',K149='F',K169='Z',K210='F',K237='U',K246='M',K269='B',K272='U',K275='Z',K277='F',K283='U',K289='X',K291='F',
  K301='U',K306='Q',K311='U',K315='U',K320='F',K342='U',K358='F',K384='M',K386='H',K390='C',K410='P',K411='P',K413='M',K418='C',K442='F',K471='N',K474='M',
  K480='P',K494='N',K496='F',K510='P',K516='B',K527='P',K540='F',K553='N',K555='N',K568='P',K569='F',K577='F',K589='F',
  K224='Z',K228='F',K231='Z',K236='P',K250='B',K252='F',K276='P',K279='F',K287='Z',K401='F',K402='P',K600='F',K604='F',K610='F',K611='Z',K617='F',K627='E',K632='U',
  K654='U',K655='F',K656='F',K657='F',K658='U',K674='U',K675='F',K679='U',K680='U',K682='U',K683='F',K684='U',K687='U',K693='F',K697='U',K708='U',K730='F',K742='F',K743='F',
  K754='F',K755='F',K805='F',K215='F',K098='S',K112='F',K343='C',K696='F',K752='F',K759='F',K761='Z',K690='F',K634='F',K060='S',K067='P',K170='F',K341='M',K372='N',K416='C',K431='M',
  K609='F',K615='P',K710='F',K750='F',K105='M',K008='F',K354='C',K497='F',K620='C',K630='F',K436='X',K172='M',K438='S',K212='F',K285='F',K606='Z',K534='F',K525='F',K698='N').items():
    OVR[k.rstrip('_')] = v
def load():
    return list(csv.DictReader(open(REG)))
def classify(x):
    if x['kid'] in OVR: return OVR[x['kid']]
    c = x['cls']
    if c in ('audit', 'obs', 'lean', 'nk', 'pend', 'cont') : return 'N'
    v = x['verdict'].lower()
    if c in ('odd', 'any'): return 'X' if 'data-level' in v else ('H' if re.search(RULES[0][1], v) else 'M')
    if c == 'menu': return 'M' if v.startswith('miss') else 'C'
    for r, p in RULES:
        if re.search(p, v): return r
    m = x['mechanism'].lower()
    for r, p in RULES[2:]:
        if re.search(p, m): return r
    return '?'
if __name__ == '__main__':
    import collections
    rows = load(); C = collections.Counter(classify(x) for x in rows); print(C)
    import sys
    for want in sys.argv[1:]:
        for x in rows:
            if classify(x) == want: print(want, x['kid'], x['mechanism'][:70], '|', x['verdict'][:110])
