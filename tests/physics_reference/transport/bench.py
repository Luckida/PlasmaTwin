from pathlib import Path
import sys,csv
import numpy as np
from scipy.special import erf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(ROOT/'src'))
from particle_kinetics import stream_open,stream_periodic,PhaseGrid
OUT=Path(__file__).parent
EV=1.602176634e-12
masses={'e':9.1093837015e-28,'p':1.67262192369e-24,'H':1.673532838e-24,'He':6.64647699e-24,'H2':3.347065676e-24}
rows=[]
def ref(N,v,t,pulse,periodic):
    shift=np.array(v)*t
    lo,hi=(.3,.5) if pulse else (0.,1.)
    a=np.arange(N)[:,None,None]/N-shift; b=a+1/N
    if not periodic:
        return N*np.maximum(0,np.minimum(b,hi)-np.maximum(a,lo))
    return N*sum(np.maximum(0,np.minimum(b,hi+k)-np.maximum(a,lo+k)) for k in range(-10,11))
fig,axs=plt.subplots(1,2,figsize=(10,3.8))
for s,m in masses.items():
 for E in (.5,1,10,20,100,200):
  speed=np.sqrt(2*EV*E/m)
  for N in (10,20,40,80):
   for sign in (-1,1):
    for periodic in (False,True):
     for pulse in (False,True):
      dt=1/(N*speed)*.65; times=np.linspace(0,2/speed,9)
      v=np.array([[sign*speed]])
      f=1000*ref(N,v,0,pulse,periodic); initial=f.sum()/N
      col=0.;last=0.
      for t in times:
       while t-last>1e-14/speed:
        h=min(dt,t-last)
        if periodic:f=stream_periodic(f,v,h,1/N)
        else:
         f,leave=stream_open(f,v,h,1/N,np.zeros_like(v),np.zeros_like(v)); col+=leave.sum()
        last+=h
       n=f.sum()/N; truth=1000*ref(N,v,t,pulse,periodic); total=truth.sum()/N
       rows.append(dict(species=s,energy_eV=E,N=N,direction=sign,periodic=periodic,pulse=pulse,t_transit=t*speed,speed_cm_s=speed,column=n,exact=total,out=col,delta_n=(n+col-initial)/initial,delta_E_eV_cm2=(n+col-initial)*E,min_f=f.min(),L1=np.abs(f-truth).sum()/N/initial))
       if s=='e' and E==20 and sign==1 and not periodic:
        if not pulse and N==80: axs[0].plot(t*speed,n/initial,'o',color='C0')
        if pulse and abs(t*speed-.25)<1e-9: axs[1].plot((np.arange(N)+.5)/N,f[:,0,0],label=str(N))
axs[0].plot([0,1,2],[1,0,0],'k--',label='Exact'); axs[0].set(xlabel='Time / crossing time',ylabel='Retained fraction',title='Vacuum, uniform beam'); axs[0].legend()
axs[1].plot([0,.55,.55,.75,.75,1],[0,0,1000,1000,0,0],'k--',label='Exact'); axs[1].set(xlabel='z (cm)',ylabel='Density (cm⁻³)',title='Localized beam after 0.25 crossing times'); axs[1].legend(title='Cells')
fig.tight_layout(); fig.savefig(OUT/'transport.png',dpi=180)
with (OUT/'transport.csv').open('w',newline='') as h:
 w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('rows',len(rows),'max conservation',max(abs(r['delta_n']) for r in rows),'minimum',min(r['min_f'] for r in rows))
for N in (10,20,40,80):
 m=[r for r in rows if r['N']==N and r['species']=='e' and r['energy_eV']==20 and r['direction']==1 and not r['periodic']]
 print(N,'uniform n max abs deviation',max(abs(r['column']-r['exact'])/1000 for r in m if not r['pulse']),'localized L1 at .25',next(r['L1'] for r in m if r['pulse'] and r['t_transit']==.25),'remaining uniform at 2t',next(r['column'] for r in m if not r['pulse'] and r['t_transit']==2))
