"""Reopen the completed e-impact project result and verify spectrum postprocessing."""
from pathlib import Path
import sys,csv
import numpy as np
from scipy.constants import h
d=Path(__file__).parent.resolve()
r=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else d.parents[1]/'validation_source'/'exact'
sys.path.insert(0,str(r/'src'))
from result_store import ResultData
from line_diagnostics import LineDiagnostics
q=ResultData(Path(sys.argv[2]) if len(sys.argv)>2 else d/'kinetic_eimpact'); diag=LineDiagnostics(q); results=[]
for row in csv.DictReader((d/'line_inventory.csv').open()):
 if row['status']!='AVAILABLE':continue
 k='A:'+row['id'];ln=diag.by_id[k];i=diag.indices[ln['upper']]
 for j,t in enumerate(q['time_s']):
  p=diag.profile(k,j)
  w=p['wavelength_nm']; J=np.trapezoid(p['emission_W_cm2_sr_nm'],w)
  exact=q['n_cm3'][j,:,i].sum()*float(row['A_s'])*h*ln['nu_Hz']*diag.dx/(4*np.pi)
  results.append(dict(id=k,time_s=t,n_upper_cm3=q['n_cm3'][j,:,i].mean(),intensity_W_cm2_sr=J,expected_W_cm2_sr=exact,equivalent_width_nm=np.trapezoid(p['absorption_percent']/100,w),center_depth_fraction=-np.expm1(-np.interp(ln['wavelength_nm'],w,p['tau'])),status='PASS' if np.isclose(J,exact,rtol=1e-7,atol=1e-24) else 'FAIL'))
name='eimpact_spectral_metrics_quick.csv' if len(sys.argv)>2 and sys.argv[2].endswith('_quick') else 'eimpact_spectral_metrics.csv'
with (d/name).open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
from collections import Counter
print(dict(Counter(x['status'] for x in results)))
print('electron excitation and inverse channels',sum(x['kind']=='excitation' for x in q.reactions),sum(x['kind']=='deexcitation' for x in q.reactions))
print('rate integral checks above verify only diagnostic from saved populations, not electron-impact cross sections')
