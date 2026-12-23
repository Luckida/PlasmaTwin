from pathlib import Path
import sys,json
import numpy as np
from validate_fields import MixtureSlab,Progress,write_csv
root=Path(sys.argv[1]).resolve();out=Path(__file__).parent
base=json.loads((out/'neutral_slab_prescribed.json').read_text())
rows=[['Nz','dt_max_s','used_steps','electron_profile_L1_relative_initial_column','proton_profile_L1_relative_initial_column','electron_escaped_fraction_exact','electron_escaped_fraction_numeric']]
t=4e-9
for N,dt in [(32,2e-10),(64,4e-10),(128,4e-10)]:
 c=json.loads(json.dumps(base));c['cells']=N;c['solver']['samples']=2;c['solver']['max_step_s']=dt
 n0=1e8;c['cell_overrides']=[dict(initial_cm3={'H+':n0 if N//4<=j<3*N//4 else 0.}) for j in range(N)]
 (out/f'ballistic_refine_z{N}.json').write_text(json.dumps(c,indent=2))
 m=MixtureSlab(c,root,Progress('off'));m.solve();i=N//2;j=m.data.resolve('H+');norm=m.dz/(n0*.5*m.length)
 lo=m.edges-m.dz;hi=m.edges
 def ref(g,f):
  left=.25*m.length+g.vz*t;right=.75*m.length+g.vz*t
  frac=np.maximum(np.minimum(hi[:,None,None],right)-np.maximum(lo[:,None,None],left),0.)/m.dz
  return np.sum(frac*f,axis=(1,2))
 e=ref(m.ge,m.initial_F[i]);p=ref(m.gh['H'],m.initial_P[i,j]);s=m.snapshots[-1];en=s['F'].sum(axis=(1,2));pn=s['n'][:,j]
 rows.append((N,dt,m.steps,abs(e-en).sum()*norm,abs(p-pn).sum()*norm,1-e.sum()*norm,1-en.sum()*norm))
 write_csv('ballistic_refinement.csv',rows)
 print(rows[-1],flush=True)
