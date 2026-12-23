from pathlib import Path
import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad
import sys,csv
ROOT=Path(sys.argv[1]).resolve();sys.path.insert(0,str(ROOT/'src'))
from particle_kinetics import PhaseGrid,stream_open,stream_periodic,EV,ME
R=Path(__file__).parent
rows=[]
for nm,m in [('e',ME),('H',1.673532838e-24)]:
 for ne,na in [(16,4),(32,8),(64,16),(128,32)]:
  T=1.;sigma=(EV*T/m)**.5
  g=PhaseGrid({'energy_min_eV':1e-4,'energy_max_eV':30.,'energy_points':ne,'angular_points':na},m)
  for label,mean in [('isotropic Maxwell',0.),('drifting Maxwell',sigma),('normal energy beam',0.)]:
   if mean:
    f=g.ion_initial(dict(Ti_K=T*11604.518,uz_cm_s=mean),1.)
   elif label.startswith('normal'):
    f=np.zeros(g.shape); f[:,-1]=np.exp(-.5*((g.e-10.)/1.)**2)*g.we; f/=f.sum()
   else:f=g.initial(dict(Te_eV=T),1.)
   for tau in (.25,1.,2.):
    t=tau/sigma
    exact_grid=float((f*np.maximum(0,1-t*np.abs(g.vz))).sum())
    if not label.startswith('normal'):
     exact_cont=quad(lambda u:max(0,1-tau*abs(u))*np.exp(-.5*(u-mean/sigma)**2)/np.sqrt(2*np.pi),-1/tau,1/tau,points=[0])[0]
    else:
     exact_cont=quad(lambda e:max(0,1-tau*np.sqrt(2*e/T))*np.exp(-.5*(e-10)**2)/np.sqrt(2*np.pi),0,T/(2*tau**2),points=None)[0]/ndtr(10)
    arr=np.broadcast_to(1000*f,(20,*g.shape)).copy(); z=np.zeros(g.shape)
    out,ex=stream_open(arr,g.vz,t,.05,z,z); per=stream_periodic(arr,g.vz,t,.05)
    rows.append(dict(species=nm,distribution=label,ne=ne,nmu=na,tau=tau,grid_ref=exact_grid,continuum_ref=exact_cont,retained=out.sum()*.05/1000,grid_err=out.sum()*.05/1000-exact_grid,quadrature_error=exact_grid-exact_cont,net_balance=(out.sum()*.05+ex.sum())/1000-1,periodic_change=per.sum()*.05/1000-1,min_distribution=out.min()))
with (R/'thermal.csv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for r in rows:
 if r['species']=='e' and r['tau']==1: print(r)
