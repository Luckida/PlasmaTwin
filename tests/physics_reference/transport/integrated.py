from pathlib import Path
src=Path(__file__).with_name('source_tests.py').read_text().split('checks=[];time=[]')[0]
exec(compile(src,'source_config','exec'))
items=[]
for s in ('H','He','H+','H2','plasma_off','plasma_field'):
 for mode in ('vacuum','periodic'):
  if s.startswith('plasma') and mode=='periodic':continue
  cfg=copy.deepcopy(base);cfg['atomic_data']['species']=['He'] if s=='He' else ['H']
  sp='H+' if s.startswith('plasma') else s
  cfg['initial_cm3']={sp:1000}
  cfg['spatial_sources']=[]
  cfg['particle_boundary']['kind']=mode; cfg['phase_grid']=grid(8);cfg['heavy_phase_grid']=grid(8)
  if s=='H2':cfg['chemistry']={'enabled':True,'directory':str(ROOT/'data/reactions'),'components_directory':str(ROOT/'data/components')}
  if s=='plasma_field':cfg['phase_grid']=grid(40);cfg['heavy_phase_grid']=grid(40);cfg['electric_field']={'mode':'poisson','left_potential_V':0.,'right_potential_V':0.}
  e_speed=np.sqrt(2*EV/ME)
  if s.startswith('plasma'): maxt=2/e_speed
  else:maxt=2/np.sqrt(2*EV*8/(M_H*(4 if s=='He' else (2 if s=='H2' else 1))))
  cfg['solver']={'t_end_s':maxt,'max_step_s':maxt/20,'min_step_s':maxt/1e6,'samples':11}
  fn=OUT/f'free_{s}_{mode}.json';fn.write_text(json.dumps(cfg,indent=2))
  try:m=MixtureSlab(cfg,OUT,progress_from_config(cfg,'off'))
  except Exception:raise
  j=m.data.resolve(sp);q=m.gh[m.states[j]['element']];m.initial_P.fill(0); m.initial_F.fill(0)
  # Assign exact resolved node, an independently prescribed initial condition.
  m.initial_P[:,j,-1,-1]=1000.
  if s.startswith('plasma'):
   ie=np.argmin(abs(m.ge.e-1.));m.initial_F[:,ie,-1]=1000.
  try:m.solve()
  except Exception:raise
  kmax=0.; dif=0.; plasma_difference=[]
  for r in m.snapshots:
   t=r['time_s'];P=r['P']; F=r['F']; nh=P[:,j].sum()*m.dz; ne=F.sum()*m.dz
   xH=np.clip(1-t*q.v[-1],0,1)*1000 if mode=='vacuum' else 1000.
   xe=(np.clip(1-t*m.ge.v[ie],0,1)*1000 if s.startswith('plasma') else 0.)
   kmax=max(kmax,np.max(abs(r['electric_field_V_cm'])))
   if s.startswith('plasma'):plasma_difference.append(abs(nh-ne))
   items.append(dict(case=s,boundary=mode,t=t,H=nh,H_ref=xH,e=ne,e_ref=xe,max_field_V_cm=np.max(abs(r['electric_field_V_cm'])),min_state=np.min(P),energy_residual_erg_cm2=r['energy'],charge_residual_per_cm2=r['charge']))
  print(s,mode,'steps',m.steps,'maxE',kmax,'final',items[-1],'max charge separation',max(plasma_difference,default=0),'species_out',m.species_out[j],'e_out',m.electron_out,flush=True)
 with (OUT/'integrated.csv').open('w',newline='') as h:
  w0=csv.DictWriter(h,fieldnames=items[0]);w0.writeheader();w0.writerows(items)
