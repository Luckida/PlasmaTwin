import os,sys,json,subprocess,csv,copy
from pathlib import Path
import numpy as np
from unittest.mock import patch
ROOT=Path(sys.argv[1]).resolve(); sys.path.insert(0,str(ROOT/'src'))
from mixture_kinetics import MixtureSlab,RetryStep
from particle_kinetics import PhaseGrid,EV,ME
from progress import progress_from_config
OUT=Path(__file__).parent/'proton'; OUT.mkdir(exist_ok=True)
grid=lambda E:{'energy_min_eV':1e-4,'energy_max_eV':E,'energy_points':16,'angular_points':4}
M_H=1.008*1.66053906892e-24
base=json.loads((ROOT/'configs/pulsed_sources.json').read_text())
for k in ('atomic_data',):
 for p in ('element_directory','cache_directory','prepared_directory'):base[k][p]=str((ROOT/'configs'/base[k][p]).resolve())
base['atomic_data']['species']=['H'];base['uranus']=None;base.pop('uranus')
base.update(initial_cm3={},electron_initial={'Te_eV':.01,'density_cm3':0.},heavy_initial={},
 cells=10,thickness_cm=1.,particle_boundary={'kind':'vacuum'},electric_field={'mode':'prescribed','Ez_V_cm':0.},
 radiation=dict(enabled=False,scale=0.,continuum_points=16,line_points=11,Tn_K=300.,angular_points=4), chemistry={'enabled':False},level_selection={'mode':'auto'},performance={'workers':1,'radiation_backend':'numpy'},
 solver={'t_end_s':2e-6,'min_step_s':1e-15,'max_step_s':4e-8,'samples':51})
base['processes']={k:False for k in ('electron_bound_bound','electron_ionization','spontaneous','two_photon','photo_bound_bound','photo_bound_free','radiative_recombination','stimulated_recombination','penning','associative_ionization','charge_exchange','dissociative_recombination','mutual_neutralization','heavy_chemistry','heavy_quenching','electron_dissociation','molecular_ionization','dissociative_ionization','dissociative_attachment','associative_detachment','molecular_photodissociation','molecular_photoionization','three_body_association')}
for k in ('diagnostics','gas'):base.pop(k,None)
def setup(s,E,kind):
 c=copy.deepcopy(base); g=grid(E if kind=='mono' else E*1.36);c['phase_grid']=g;c['heavy_phase_grid']=g
 q=PhaseGrid(g,ME if s=='e' else M_H)
 f=np.zeros(q.shape)
 if kind=='mono':f[-1,-1]=1.
 else:
  f[:,-1]=np.exp(-.5*((q.e-E)/(.25*E))**2)*q.we
  f/=f.sum()
 tab=OUT/f'phase_{s}_{E:g}_{kind}.csv'
 mu_nodes=np.sort(np.r_[q.mu,1-4*q.wmu[-1]]); wm=np.diff(mu_nodes);wm=np.r_[wm[0]/2,(wm[1:]+wm[:-1])/2,wm[-1]/2]
 raw=np.zeros((len(q.e),len(mu_nodes)));raw[:,-1]=f[:,-1]/q.we/(2*q.wmu[-1]);raw/=q.we@raw@wm
 with tab.open('w') as f0:
  f0.write('energy_eV;mu;probability_per_eV_mu\n')
  for i,en in enumerate(q.e):
   for j,mu in enumerate(mu_nodes):f0.write(f'{en:.17g};{mu:.17g};{raw[i,j]:.17g}\n')
 speed=np.sqrt(2*EV*E/q.mass) if kind=='mono' else float((f*q.vz).sum())
 c['spatial_sources']=[dict(id='beam',mode='electrons' if s=='e' else 'ions',species='e' if s=='e' else 'H+',position_cm=0.,start_s=2e-7,stop_s=4e-7,rate_cm2_s=1000*speed,distribution={'kind':'phase_table','distribution_file':str(tab)})]
 return c,speed
checks=[];time=[]
for s in ('p',):
 for E in (.5,1,5,10,15,20,30):
  for kind in ('mono','spread'):
   c,speed=setup(s,E,kind)
   name=f'{s}_{E:g}_{kind}';fn=OUT/(name+'.json');fn.write_text(json.dumps(c,indent=2))
   if E==.5 and kind=='mono':
    ret=subprocess.run([sys.executable,str(ROOT/'src'/'mixture_kinetics.py'),'--config',str(fn),'--check','--progress','off'],cwd=OUT,text=True,capture_output=True)
    (OUT/(s+'_exact_cli.txt')).write_text(ret.stdout+ret.stderr)
    ret.check_returncode()
   cc=copy.deepcopy(c)
   try:m=MixtureSlab(cc,OUT,progress_from_config(cc,'off'))
   except Exception as ex:
    raise

   q=m.ge if s=='e' else m.gh['H']; j=m.sources.items[0]['index']; phase=m.sources.items[0]['phase']; w=m.sources.items[0]['weights']
   src=c['spatial_sources'][0]['rate_cm2_s'];real=m._local; raised=[False];
   def mock(z,dt,psi):
    if not raised[0] and m.sources.column.sum()>0:
     raised[0]=True; raise RetryStep('independent source rollback check')
    return real(z,dt,psi)
   if E==.5 and kind=='mono':
    with patch.object(m,'_local',side_effect=mock):m.solve()
   else:m.solve()
   maxd=0.;peak=0; minval=0.
   for r in m.snapshots:
    t=r['time_s']; col=r['source_column'][0]; expected=src*max(0.,min(t,4e-7)-2e-7); maxd=max(maxd,abs(col-expected)/(src*2e-7))
    P=r['F'] if s=='e' else r['P'][:,j]; n=P.sum()*m.dz
    # Independent characteristic convolution: integrate flux over deposition cell, pulse start/stop, and phase nodes.
    zz=np.linspace(0,m.dz,1001)[:,None,None]; exit=np.divide(1-zz,q.vz,out=np.full((1001,*q.shape),np.inf),where=q.vz>0)
    duration=np.maximum(0.,min(t,4e-7)-np.maximum(2e-7,t-exit))
    ref=src*np.trapezoid((duration*phase).sum(axis=(1,2)),zz[:,0,0])/m.dz
    minval=min(minval,float(P.min()))
    time.append(dict(case=name,t=t,injected=col,injected_ref=expected,remaining=n,remaining_ref=ref))
   r=m.snapshots[-1];P=r['F'] if s=='e' else r['P'][:,j];n=P.sum()*m.dz; out=m.electron_out if s=='e' else m.species_out[j]; exact=src*2e-7
   q_e=(P*(q.e[:,None]+(m.internal[j] if j is not None else 0.))).sum()*m.dz*EV
   checks.append(dict(case=name,source_energy_eV=float((phase*q.e[:,None]).sum()),injected=r['source_column'][0],expected=exact,remaining=n,escaped=out,ledger=(n+out-exact)/exact,max_pulse_err=maxd,energy_rel=(q_e+m.energy_out-r['source_energy'])/r['source_energy'],minimum=minval,retries=m.rejected,max_other_population=max(float(z['P'].sum()-z['P'][:,j].sum()) if s=='p' else float(z['P'].sum()) for z in m.snapshots),quality_charge_residual=r['charge']))
   print(checks[-1],flush=True)
   for dest,table in [('sources.csv',checks),('pulse_history.csv',time)]:
    with (OUT/dest).open('w',newline='') as h:
     w0=csv.DictWriter(h,fieldnames=table[0]);w0.writeheader();w0.writerows(table)
