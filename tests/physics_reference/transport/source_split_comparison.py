from pathlib import Path
import numpy as np
import csv,sys
ROOT=Path(sys.argv[1]).resolve();sys.path.insert(0,str(ROOT/'src'))
from particle_kinetics import stream_open,EV
v=float(np.sqrt(EV/(1.008*1.66053906892e-24)));vz=np.array([[v]]);source=1000*v;dose=source*2e-7
rows=[]
for N in (10,20,40,80):
 for cfl in (.39,.8,1.,1.3):
  f=np.zeros((N,1,1));z=np.zeros((1,1)); t=0.;dt=cfl/N/v; maxe=0.; left=0.
  for target in np.linspace(0,2e-6,101)[1:]:
   while t<target-1e-20:
    step=min(dt,target-t)
    on=2e-7-1e-21 <=t<4e-7-1e-21
    if on:f[0]+=source*step*N/2
    f,o=stream_open(f,vz,step,1/N,z,z);left+=o.sum()
    if on:f[0]+=source*step*N/2
    t+=step
   t=target
   d=np.linspace(0,1/N,3001)
   theoretical=source*np.trapezoid(np.maximum(0,np.minimum(target,4e-7)-np.maximum(2e-7,target-(1-d)/v)),d)*N
   err=abs(f.sum()/N-theoretical)/dose;maxe=max(maxe,err)
  rows.append(dict(cells=N,CFL=cfl,max_delay_error=maxe,final_remaining=f.sum()/N,number_ledger=(f.sum()/N+left-dose)/dose))
p=Path(__file__).parent/'source_split_comparison.csv'
with p.open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
