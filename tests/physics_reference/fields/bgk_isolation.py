from pathlib import Path
import sys
import numpy as np
from validate_fields import cfg,MixtureSlab,Progress,write_csv
root=Path(sys.argv[1]).resolve();c=cfg(1,t=1e-10,step=2e-11)
c['initial_cm3']={'H+':1e9};c['collisions'].update(ee_bgk=True,ii_bgk=True)
m=MixtureSlab(c,root,Progress('off'));j=m.data.resolve('H+');ge=m.ge;gi=m.gh['H']
m.F[0]=ge.ion_initial(dict(Ti_K=550.,uz_cm_s=6e6),7e8)+ge.ion_initial(dict(Ti_K=850.,uz_cm_s=-2e6),3e8)
m.P[0,j]=gi.ion_initial(dict(Ti_K=550.,uz_cm_s=6e4),7e8)+gi.ion_initial(dict(Ti_K=850.,uz_cm_s=-2e4),3e8)
states=[(ge,m.F[0].copy()),(gi,m.P[0,j].copy())];dt=3e-7
targets=[g.maximum_entropy(f) for g,f in states]
rows=[['species','density_relative_residual','energy_relative_residual','pz_relative_residual','measured_distance_ratio','expected_BGK_exp_ratio','isotropy_before_Pparallel_over_Pperp','isotropy_after_Pparallel_over_Pperp','minimum_density_node']]
m._binary(0,dt)
for s,g,x,y,z in zip(('e','H+'),(ge,gi),(f for g,f in states),(m.F[0],m.P[0,j]),targets):
 a=g.moments(x);b=g.moments(y);n=a['ne_cm3'];T=a['T_moment_eV'];nu=10*n*T**-1.5*(2.91e-6 if s=='e' else 4.8e-8/np.sqrt(gi.mass/1.67262192595e-24))
 rows.append([s,*[(b[k]-a[k])/abs(a[k]) for k in ('ne_cm3','energy_eV_cm3','momentum_g_cm2_s')],np.linalg.norm(y-z)/np.linalg.norm(x-z),np.exp(-nu*dt),a['P_parallel_erg_cm3']/a['P_perp_erg_cm3'],b['P_parallel_erg_cm3']/b['P_perp_erg_cm3'],y.min()])
write_csv('bgk_isolation.csv',rows)
