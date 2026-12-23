from pathlib import Path
import numpy as np
from validate_fields import write_csv
f=Path(__file__).with_name('plasma_oscillations.csv')
x=np.genfromtxt(f,names=True,dtype=None,encoding='utf-8',delimiter=',')
rows=[['run','first_crossing_Tpe','second_crossing_Tpe','third_crossing_Tpe','omega_over_reference_from_same_direction_crossings','RMS_of_unfitted_deviation_from_cold_cosine']]
for k in np.unique(x['run']):
 r=x[x['run']==k]; t=r['t_over_period'];a=r['perturbation_differential_E_V_cm']/r['perturbation_differential_E_V_cm'][0]
 ix=np.where(a[1:]*a[:-1]<0)[0]; ts=t[ix]-a[ix]*(t[ix+1]-t[ix])/(a[ix+1]-a[ix])
 rows.append((k,*ts[:3],1/(ts[2]-ts[0]),np.sqrt(np.mean((a-np.cos(2*np.pi*t))**2))))
write_csv('plasma_frequency_zero_crossings.csv',rows)
