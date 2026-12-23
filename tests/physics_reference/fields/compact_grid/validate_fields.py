from pathlib import Path
import sys,json,csv,copy
import numpy as np
from scipy.optimize import least_squares
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parents[2]/'validation_source/exact'
sys.path.insert(0,str(root/'src'))
from mixture_kinetics import MixtureSlab,QE,EV,ME
from progress import Progress
out=Path(__file__).resolve().parent
def cfg(cells=2,t=1e-10,step=2e-11):
 return dict(schema='MixtureKineticSlab-2.1', atomic_data=dict(species=['H'],nmax=9,local_tables=True,prepared_directory=str(root/'data/elements'),element_directory=str(root/'data/elements'),offline=True),initial_cm3={'H+':1e8},
   electron_initial=dict(Te_eV=.05),heavy_initial=dict(H=dict(Ti_K=50.)),cells=cells,thickness_cm=1.,
   phase_grid=dict(energy_min_eV=1e-8,energy_max_eV=10.,energy_points=64,angular_points=8),
   heavy_phase_grid=dict(energy_min_eV=1e-9,energy_max_eV=1.,energy_points=48,angular_points=8),
   level_selection=dict(mode='all',missing_data='report'),
   processes={k:False for k in ('electron_bound_bound','electron_ionization','spontaneous','two_photon','photo_bound_bound','photo_bound_free','radiative_recombination','stimulated_recombination')},
   chemistry=dict(enabled=False),radiation=dict(enabled=False,continuum_points=16,angular_points=2,electron_scattering=False),collisions=dict(ee_bgk=False,ii_bgk=False,ei_binary=False,neutral_elastic=False),
   electric_field=dict(mode='prescribed',Ez_V_cm=10.),particle_boundary=dict(kind='periodic'),
   performance=dict(workers=1,radiation_backend='numpy'),solver=dict(t_end_s=t,max_step_s=step,min_step_s=1e-16,samples=6,max_steps=5000))
def write_csv(name,rows):
 with (out/name).open('w',newline='') as f:
  w=csv.writer(f);w.writerows(rows)
def run(c,name):
 (out/f'{name}.json').write_text(json.dumps(c,indent=2))
 m=MixtureSlab(c,root,Progress('off'));m.solve()
 print(name,m.steps,len(m.channels),flush=True)
 return m
def prescribed():
 rows=[['run','t_s','e_v_cm_s','p_v_cm_s','analytic_du_e_cm_s','analytic_du_p_cm_s','energy_err_rel','energy_err_vs_field_work','electric_work_erg_cm2','e_momentum_defect_rel_expected_impulse','p_momentum_defect_rel_expected_impulse']]
 for tag,ng,sg,dt,F in [('base',64,8,2e-11,10.),('fine',128,16,1e-11,10.),('reversed',64,8,2e-11,-10.)]:
  c=cfg(step=dt);c['electric_field']['Ez_V_cm']=F
  for x in ('phase_grid','heavy_phase_grid'): c[x].update(energy_points=ng,angular_points=sg)
  m=run(c,'prescribed_'+tag); j=m.data.resolve('H+'); g=m.gh['H']
  e0=m.ge.moments(m.snapshots[0]['F'].sum(axis=0))['uz_cm_s'];p0=g.moments(m.snapshots[0]['P'][:,j].sum(axis=0))['uz_cm_s']
  for s in m.snapshots:
   t=s['time_s'];de=-QE*1e7*F*t/ME; di=QE*1e7*F*t/g.mass
   e=m.ge.moments(s['F'].sum(axis=0))['uz_cm_s']; p=g.moments(s['P'][:,j].sum(axis=0))['uz_cm_s']
   rows.append((tag,t,e,p,de,di,s['energy']/m.initial_energy,s['energy']/max(abs(s['field_work']),1e-300),s['field_work'],(e-e0-de)/abs(de) if t else 0.,(p-p0-di)/abs(di) if t else 0.))
 write_csv('prescribed.csv',rows)
def poisson_static():
 from types import SimpleNamespace
 from unittest.mock import patch
 import mixture_kinetics as mk
 rows=[['cells','case','max_face_Gauss_residual_rel','max_center_E_error_rel','max_discrete_Poisson_residual_rel','E_center_left_V_cm','E_center_right_V_cm','continuum_analytic_E_relative_error']]
 EPS=8.8541878128e-12
 for N in [1,2,8,32,64]:
  dz=.005/N; x=(np.arange(N)+.5)*dz
  for case,nn,vl,vr in [('neutral_constant',np.zeros(N),2.,-3.),('neutral_offset',np.zeros(N),12.,7.),('uniform_positive',np.full(N,3e9),0.,0.),('sine_charge',3e9*np.sin(2*np.pi*x/(N*dz)),2.,0.)]:
   obj=SimpleNamespace(n=(1e10+nn)[:,None],F=np.full((N,1,1),1e10),charges=np.array([1.]),cells=N,dz=dz*100,bound={'kind':'vacuum'},cfg={'electric_field':dict(mode='poisson',left_potential_V=vl,right_potential_V=vr)})
   recorded=[]; standard=mk.solve_banded
   def inspect(band,args,b,**kw):
    phi=standard(band,args,b,**kw);recorded.append(phi.copy());return phi
   with patch.object(mk,'solve_banded',side_effect=inspect): test=MixtureSlab.field_E(obj)
   phi=recorded[0];rho=nn*QE*1e6
   faces=np.r_[-2*(phi[0]-vl)/dz,-np.diff(phi)/dz,-2*(vr-phi[-1])/dz]
   gauss=np.diff(faces)-rho*dz/EPS
   exact=np.r_[0,np.cumsum(rho*dz/EPS)]
   exact+=(vl-vr)/(.005)-np.mean((exact[1:]+exact[:-1])/2)
   center=(exact[1:]+exact[:-1])/200
   bhat=np.r_[2*vl-phi[0],phi,2*vr-phi[-1]];r=-bhat[:-2]+2*bhat[1:-1]-bhat[2:]-rho*dz**2/EPS
   scale=max(abs(vl),abs(vr),np.max(abs(phi)),np.max(abs(rho*dz**2/EPS)),1e-100)
   exact_analytic=(vl-vr)/.005+np.zeros(N)
   if case=='uniform_positive':exact_analytic+=rho[0]/EPS*(x-.005/2)
   if case=='sine_charge':exact_analytic-=3e9*QE*1e6/(EPS*(2*np.pi/.005))*np.cos(2*np.pi*x/.005)
   ea=exact_analytic/100; eaerr=np.max(abs(test-ea))/max(np.max(abs(ea)),1e-100)
   rows.append((N,case,np.max(abs(gauss))/max(np.max(abs(faces)),np.max(abs(exact)),1e-100),np.max(abs(test-center))/max(np.max(abs(center)),1e-100),np.max(abs(r))/scale,test[0],test[-1],eaerr))
 obj.bound['kind']='periodic'
 try:MixtureSlab.field_E(obj)
 except ValueError as e:(out/'poisson_periodic_rejection.txt').write_text(str(e)+'\n')
 else:raise AssertionError('Poisson accepted unsupported periodic boundary')
 write_csv('poisson_static.csv',rows)
def pulse():
 EPS=8.8541878128e-12; omega=np.sqrt(1e16*QE**2/(ME*1e-3*EPS));period=2*np.pi/omega
 rows=[['run','t_over_period','t_s','perturbation_differential_E_V_cm','cold_reference_normalized','fit_normalized','neutral_baseline_charge_as_fraction_N0','perturbed_net_charge_as_fraction_N0']]; fitrows=[['run','cells','max_step_s','omega_analytic_rad_s','omega_fit_rad_s','relative_fit_error','fit_residual_rms_relative','physical_field_energy_export_status']]
 for name,N,dt in [('compact_Nz24',24,period/56),('compact_Nz48',48,period/56)]:
  c=cfg(N,t=1.4*period,step=dt);c['initial_cm3']={'H+':1e10};c['solver']['samples']=29
  c['electric_field']={'mode':'poisson','left_potential_V':0.,'right_potential_V':0.};c['particle_boundary']={'kind':'vacuum'};c['electron_initial']['Te_eV']=.0001; c['thickness_cm']=.20
  c['phase_grid'].update(energy_max_eV=50.,energy_points=32,angular_points=4)
  c['heavy_phase_grid'].update(energy_max_eV=4.,energy_points=24,angular_points=4)
  x=(np.arange(N)+.5)/N; sel=(x>.17)&(x<.83)
  mode=np.sin(2*np.pi*x[sel]); e0=np.zeros_like(mode)
  E=[]
  for a,label in [(0.,'baseline'),(.0002,'perturbed')]:
   c['cell_overrides']=[dict(electron_initial=dict(c['electron_initial'],density_cm3=1e10*(1+a*np.cos(2*np.pi*q)))) for q in x]
   m=run(c,f'plasma_{name}_{label}')
   series=np.array([s['electric_field_V_cm'][sel] for s in m.snapshots])
   charge=np.array([sum(s['n']@m.charges-s['F'].sum(axis=(1,2)))/(N*1e10) for s in m.snapshots])
   E.append((series,charge))
  aa=(E[1][0]-E[0][0])@mode/(mode@mode);times=np.array([s['time_s'] for s in m.snapshots]); tt=times/period
  y=aa/aa[0]
  def curve(p):return p[0]*np.cos(2*np.pi*p[1]*tt+p[2])*np.exp(-p[3]*tt)+p[4]
  fit=least_squares(lambda p:curve(p)-y,[1.,1.,0.,.04,0.],bounds=([.01,.5,-1.,-.5,-.4],[2.,1.5,1.,2.,.4]))
  for row in zip(np.repeat(name,len(tt)),tt,times,aa,np.cos(2*np.pi*tt),curve(fit.x),E[0][1],E[1][1]):rows.append(row)
  fitrows.append((name,N,dt,omega,omega*fit.x[1],abs(fit.x[1]-1.),np.sqrt(np.mean(fit.fun**2)),'not_checked'))
  write_csv('plasma_oscillations.csv',rows);write_csv('plasma_frequency_fit.csv',fitrows)
def slab():
 summary=[['run','t_s','N_e_cm_2','N_p_cm_2','left_system_e_fraction','left_system_p_fraction','net_column_charge_by_initial_e','maximum_local_charge_by_n0','Emax_abs_V_cm','closed_nuclei_residual_relative','closed_charge_residual_relative','particle_energy_minus_field_work_residual_relative']]
 profiles=[['run','time_s','x_cm','n_e_cm3','n_p_cm3','E_V_cm']]
 for mode in ('prescribed','poisson'):
  c=cfg(32,t=4e-9,step=4e-10);c['phase_grid'].update(energy_max_eV=100.,energy_points=128);c['heavy_phase_grid'].update(energy_max_eV=4.,energy_points=24,angular_points=4);c['thickness_cm']=.18;c['particle_boundary']={'kind':'vacuum'}
  c['electric_field']={'mode':mode,'Ez_V_cm':0.} if mode=='prescribed' else {'mode':mode,'left_potential_V':0.,'right_potential_V':0.}
  n0=1e8;c['cell_overrides']=[dict(initial_cm3={'H+':n0 if 8<=j<24 else 0.}) for j in range(32)]
  m=run(c,f'neutral_slab_{mode}');j=m.data.resolve('H+');ncol=float(m.initial_F.sum()*m.dz)
  for s in m.snapshots:
   e=s['F'].sum(axis=(1,2));p=s['n'][:,j];t=s['time_s'];e_col=float(e.sum()*m.dz);p_col=float(p.sum()*m.dz)
   rows=(mode,t,e_col,p_col,(ncol-e_col)/ncol,(ncol-p_col)/ncol,(p_col-e_col)/ncol,np.max(abs(p-e))/n0,np.max(abs(s['electric_field_V_cm'])),np.max(abs(s['nuclei']))/ncol,abs(s['charge'])/ncol,s['energy']/m.initial_energy)
   summary.append(rows)
   profiles.extend(zip(np.repeat(mode,len(e)),np.repeat(t,len(e)),m.edges-.5*m.dz,e,p,s['electric_field_V_cm']))
  write_csv('neutral_slab_balance.csv',summary);write_csv('neutral_slab_profiles.csv',profiles)

if __name__=='__main__':
 method=sys.argv[2] if len(sys.argv)>2 else 'all'
 if method in ('all','prescribed'):prescribed()
 if method in ('all','static'):poisson_static()
 if method in ('all','dynamic'):pulse()
 if method in ('all','slab'):slab()
