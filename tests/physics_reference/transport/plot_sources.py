from pathlib import Path
import numpy as np
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).parent
fig,axes=plt.subplots(2,2,figsize=(10,6))
spec=[]
for i,(label,p) in enumerate([('Electron',root),('Proton',root/'proton')]):
  cases=list(csv.DictReader((p/'pulse_history.csv').open()))
  for j,case in enumerate([list(dict.fromkeys(r['case'] for r in cases))[0],list(dict.fromkeys(r['case'] for r in cases))[1]]):
    x=np.array([[float(r[k]) for k in ('t','injected','injected_ref','remaining','remaining_ref')] for r in cases if r['case']==case])
    sc=x[:,2].max()
    a=axes[j,i];a.plot(x[:,0]*1e6,x[:,1]/sc,label='Injected',color='C0');a.plot(x[:,0]*1e6,x[:,2]/sc,':',label='Injected analytical',color='k');a.plot(x[:,0]*1e6,x[:,3]/sc,'o-',ms=2,label='In slab',color='C1');a.plot(x[:,0]*1e6,x[:,4]/sc,'--',label='In slab analytical',color='C3')
    a.set(xlabel='Time (µs)',ylabel='Column / injected dose',title=f"{label}, {case.split('_')[-1]}")
    if not i and not j:a.legend(fontsize=8,loc='center right')
  for case in sorted({r['case'] for r in cases}):
    x=np.array([[float(r[k]) for k in ('t','injected_ref','remaining','remaining_ref')] for r in cases if r['case']==case])
    spec.append((case,max(abs(x[:,2]-x[:,3]))/max(x[:,1]),x[-1,2],x[-1,3]))
q=root/'electron_quick'/'pulse_history.csv'
if q.exists():
  cases=list(csv.DictReader(q.open()))
  for case in sorted({r['case'] for r in cases}):
    x=np.array([[float(r[k]) for k in ('t','injected_ref','remaining','remaining_ref')] for r in cases if r['case']==case])
    spec.append((case+'_quick',max(abs(x[:,2]-x[:,3]))/max(x[:,1]),x[-1,2],x[-1,3]))
fig.tight_layout();fig.savefig(root/'source_pulses.png',dpi=180)
with (root/'source_reference_errors.csv').open('w',newline='') as h:
 w=csv.writer(h);w.writerow(['case','max_remaining_column_error_per_final_dose','final_remaining','final_remaining_analytic']);w.writerows(spec)
