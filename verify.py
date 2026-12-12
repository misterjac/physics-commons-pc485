"""Check the exact ghosts and re-evaluate every digitized point using ordinary Lorentzians."""
from pathlib import Path
import math
import csv
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from protocol import check
from certify import certify,COLD,HOT,D
check()
base=Path(__file__).resolve().parent
rows=list(csv.DictReader((base/'silver.csv').open()))
ensembles=list(csv.DictReader((base/'ensembles.csv').open()))
kb=8.617333262145e-5
for tau in sorted(set(float(r['tau_s']) for r in ensembles)):
    species=[(float(r['energy_eV']),float(r['weight'])) for r in ensembles if float(r['tau_s'])==tau]
    assert all(w>0 for _,w in species)
    max_power=0.
    for r in rows:
        t=100+(float(r['x_px'])-316)*500/273
        y=float(r['y_px'])
        def shape(f):
            ratios=[2*math.pi*f*tau*math.exp(e/(kb*t)) for e,w in species]
            return sum(2*w*x/(1+x*x) for x,(_,w) in zip(ratios,species))
        if r['kind']=='noise':
            max_power=max(max_power,abs(shape(20)/10**((222-y)/85.5)-1))
        else:
            eps=1e-5
            slope=1-(math.log(shape(20*math.exp(eps)))-math.log(shape(20*math.exp(-eps))))/(2*eps)
            assert abs(slope-(1+(444-y)/255))<float(r['halfheight_px'])/255+2e-6
    print(f'Ordinary Lorentzian sum with tau0={tau:.0e}s: relative power residual <= {max_power:.5f}; five local-slope proxies within digitized bars.')
    assert max_power<.09
a=certify(COLD,'0','.50',D('1e-11'))
b=certify(HOT,'1.20','1.80',D('1e-14'))
assert 1-a-b>.988
print('Certified shares on continuous energy and attempt-time ranges: middle band exceeds 98.8%.')
