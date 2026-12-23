"""Rest mass ledger recovered from independent charge and stoichiometric columns.
Physical nuclear masses here use a neutral-isotope-averaged atomic-mass proxy
minus Z free electron masses; neglect changes in binding mass (not modeled by solver).
H,He atomic mass entries are the source's constants, not measured for a mixture.
"""
from pathlib import Path
import csv,sys
D=Path(__file__).parent
me=9.1093837139e-28
amu=1.66053906892e-24
els={'H':(1.008,1),'He':(4.002602,2)}
def species(s):
    if s=='e':return {},-1
    if s=='HeH+':return {'H':1,'He':1},1
    if s in ('H-','H2','H2+','H3+'):
        return {'H':{'H-':1,'H2':2,'H2+':2,'H3+':3}[s]},(1 if s.endswith('+') else -1 if s.endswith('-') else 0)
    el,stage=s.split(':')[0].split('_');return {el:1},int(stage)
rows=[]
for f in sorted(D.glob('*_balances.csv')):
    with f.open() as g:
        for i,r in enumerate(csv.DictReader(g)):
            comp={'H':0.,'He':0.};electrons=free=0.
            for k,v in r.items():
                if not k.startswith('population_'):continue
                name=k.removeprefix('population_');N=float(v);nu,q=species(name)
                for el,n in nu.items():comp[el]+=n*N
                if name=='e':free=N
                electrons+=N*(sum(els[el][1]*n for el,n in nu.items())-q)
            mn=sum(comp[el]*(a*amu-z*me) for el,(a,z) in els.items())
            mt=mn+electrons*me
            if i==0:mn0,mt0=mn,mt
            rows.append(dict(case=r['case'],t_s=r['t_s'],N_H_cm2=comp['H'],N_He_cm2=comp['He'],free_electrons_cm2=free,total_bound_and_free_electrons_cm2=electrons,nuclei_g_cm2=mn,total_rest_mass_g_cm2=mt,nuclei_mass_residual_g_cm2=mn-mn0,full_mass_residual_g_cm2=mt-mt0,full_mass_residual_rel=(mt-mt0)/max(abs(mt0),1e-300)))
with (D/'mass_audit.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('max relative',max(abs(r['full_mass_residual_rel']) for r in rows))
