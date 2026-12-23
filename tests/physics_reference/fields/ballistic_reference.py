from pathlib import Path
import sys,json
import numpy as np
from validate_fields import MixtureSlab,Progress,write_csv
root=Path(sys.argv[1]).resolve();out=Path(__file__).parent
c=json.loads((out/'neutral_slab_prescribed.json').read_text())
m=MixtureSlab(c,root,Progress('off'));j=m.data.resolve('H+');i=16
lo=(m.edges-m.dz);hi=m.edges
assert m.cells==32
def reference(g,f,t):
 left=.25*m.length+g.vz*t;right=.75*m.length+g.vz*t
 frac=np.maximum(np.minimum(hi[:,None,None],right)-np.maximum(lo[:,None,None],left),0.)/m.dz
 return np.sum(frac*f,axis=(1,2))
d=np.genfromtxt(out/'neutral_slab_profiles.csv',names=True,dtype=None,encoding='utf-8',delimiter=',')
d=d[d['run']=='prescribed'];ncol=m.initial_F.sum()*m.dz
rows=[['time_s','x_cm','e_analytic_cm3','p_analytic_cm3','e_numeric_cm3','p_numeric_cm3']]
q=[['time_s','e_l1_rel_column','p_l1_rel_column','e_escape_exact_fraction','e_escape_numeric_fraction','p_escape_exact_fraction','p_escape_numeric_fraction']]
for t in np.unique(d['time_s']):
 e=reference(m.ge,m.initial_F[i],t);p=reference(m.gh['H'],m.initial_P[i,j],t);r=d[d['time_s']==t];en=r['n_e_cm3'];pn=r['n_p_cm3']
 rows.extend(zip(np.repeat(t,32),m.edges-.5*m.dz,e,p,en,pn))
 norm=m.dz/ncol
 q.append((t,np.sum(abs(e-en))*norm,np.sum(abs(p-pn))*norm,1-e.sum()*norm,1-en.sum()*norm,1-p.sum()*norm,1-pn.sum()*norm))
write_csv('neutral_slab_exact_ballistic_profiles.csv',rows)
write_csv('neutral_slab_exact_ballistic_summary.csv',q)
