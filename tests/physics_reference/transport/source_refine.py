from pathlib import Path
import numpy as np
import csv,sys
ROOT=Path(sys.argv[1]).resolve();sys.path.insert(0,str(ROOT/'src'))
from particle_kinetics import stream_open,EV
from spatial_sources import SpatialSources
from types import SimpleNamespace
v=float(np.sqrt(EV/(1.008*1.66053906892e-24)));vz=np.array([[v]]);source=1000*v;dose=source*2e-7
rows=[]
for N in (10,20,40,80):
 for cfl in (.39,.8,1.,1.3):
  f=np.zeros((N,1,1));z=np.zeros((1,1)); t=0.;dt=cfl/N/v; maxe=0.; left=0.
  for target in np.linspace(0,2e-6,101)[1:]:
   m=SimpleNamespace(cells=N,dz=1/N)
   w=np.zeros(N);w[0]=N
   row=dict(start_s=2e-7,stop_s=4e-7,weights=w,rate_cm2_s=source,phase=np.ones_like(vz))
   while t<target-1e-20:
    step=min(dt,target-t)
    t+=step
    f=SpatialSources.free_stream(SimpleNamespace(model=m),row,SimpleNamespace(vz=vz,shape=vz.shape),t)
   t=target
   # Independent integrated outward flux for a uniform deposition cell.
   crossing=np.array([(1-1/N)/v,1/v])
   def spilled(age):
    lo,hi=crossing
    if age<=lo:return 0.
    if age>=hi:return age-(lo+hi)/2
    return (age-lo)**2/(2*(hi-lo))
   left=source*(spilled(t-2e-7)-spilled(t-4e-7))
   d=np.linspace(0,1/N,3001)
   theoretical=source*np.trapezoid(np.maximum(0,np.minimum(target,4e-7)-np.maximum(2e-7,target-(1-d)/v)),d)*N
   err=abs(f.sum()/N-theoretical)/dose;maxe=max(maxe,err)
  rows.append(dict(cells=N,CFL=cfl,max_delay_error=maxe,final_remaining=f.sum()/N,number_ledger=(f.sum()/N+left-dose)/dose))
p=Path(__file__).parent/'source_refine.csv'
with p.open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
