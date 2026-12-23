"""Static independent nuclear/charge check of raw declared reaction branches."""
from pathlib import Path
from collections import Counter
import csv,json,re,sys
ROOT=Path(sys.argv[1]).resolve();OUT=Path(__file__).parent
def read(f):return json.loads(f.read_text(encoding='utf-8-sig'))
components={c['id']:(c['nuclei'],c['charge']) for f in (ROOT/'data/components').glob('*.json') for c in read(f)['components']}
roman={'I':0,'II':1,'III':2,'IV':3}
def resolve(s,selector):
    if s in components:return components[s]
    if s in ('e','e-'):return {},-1
    if isinstance(selector,dict) and {'element','charge'}<=selector.keys():return {selector['element']:1},int(selector['charge'])
    for motif in [r'^([A-Z][a-z]?)_(\d+):.+$',r'^([A-Z][a-z]?)(\+|-|2\+|3\+)?(?:\(.+\)|I_.+)?$']:
        m=re.fullmatch(motif,s)
        if m:
            a,b=m.groups();return {a:1}, {None:0,'-':-1,'+':1,'2+':2,'3+':3}.get(b,int(b) if b and b.isdigit() else 0)
    m=re.fullmatch(r'([A-Z][a-z]?) (I|II|III|IV)',s)
    if m:return {m[1]:1},roman[m[2]]
    raise ValueError(s)
rows=[]
for file in sorted((ROOT/'data/reactions').glob('*/reactions.json')):
    d=read(file)
    for r in d['reactions']:
        report={};delta=Counter();q=0
        for sign,side in [(1,'products'),(-1,'reactants')]:
            for s,n in r[side].items():
                assert isinstance(n,int) and n>0
                els,ch=resolve(s,d.get('selectors',{}).get(s))
                for el,num in els.items():delta[el]+=sign*n*num
                q+=sign*n*ch
        dn={k:v for k,v in sorted(delta.items()) if v}
        rows.append(dict(bank=file.parent.name,id=r['id'],family=r['kind'],reactants=json.dumps(r['reactants']),products=json.dumps(r['products']),delta_nuclei=json.dumps(dn),delta_charge=q,status='PASS' if not dn and q==0 else 'FAIL'))
with (OUT/'stoichiometry_inventory.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(len(rows),Counter(r['status'] for r in rows))
print(Counter(r['family'] for r in rows))
