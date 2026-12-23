from pathlib import Path
import sys,csv
import numpy as np
root=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(root/'src'))
from particle_kinetics import PhaseGrid,EV,ME
rows=[['energy_points','loaded_node_eV','target_eV','original_grid_moment_speed_bound_cm_s','exact_single_beam_vz_cm_s','measured_vz_cm_s','relative_momentum_error','relative_energy_error','amount_residual']]
for n in (16,32,64,128):
 g=PhaseGrid(dict(energy_min_eV=.005,energy_max_eV=50.,energy_points=n,angular_points=8),ME)
 i=int(np.searchsorted(g.e,2.0)-1);f=np.zeros(g.shape);f[i,-1]=1.
 goal=.5*(g.e[i]+g.e[i+1]);v=(2*EV*goal/ME)**.5
 previous_bound=.5*(g.v[i]+g.v[i+1])
 a,_,_=g.kick(f,v-g.v[i]);m=g.moments(a)
 rows.append((n,g.e[i],goal,previous_bound,v,m['uz_cm_s'],(m['uz_cm_s']-v)/v,(m['energy_eV_cm3']-goal)/goal,m['ne_cm3']-1))
with Path(__file__).with_name('phase_kick_counterexample.csv').open('w',newline='') as f:csv.writer(f).writerows(rows)
