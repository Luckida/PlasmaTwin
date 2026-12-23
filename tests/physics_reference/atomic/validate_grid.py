from validate_atomic import *

def continuous_triangular(xs,gap,E0,w=.05):
 a=max(E0-w,gap,xs[0,0]);b=min(E0+w,xs[-1,0])
 cuts=sorted(set([a,b]+[x for x in [E0,*xs[:,0]] if a<x<b]))
 if a>=b:return 0.
 def f(E):return (1-abs(E-E0)/w)/w*float(sref(E,xs,gap))
 return math.fsum(quad(f,l,u,epsabs=1e-50,epsrel=1e-10)[0] for l,u in zip(cuts[:-1],cuts[1:]))

rows=[]
for el,proc,target,E0 in [('H','excitation','L003',11.5),('H','ionization',None,30.),('He','ionization',None,23.5),('He','ionization',None,40.)]:
 i=f'{el}_0:L001';j=f'{el}_0:{target}' if target else None
 typ='electron_'+proc; ident=f'CE:{i}->{j}' if j else f'ION:{i}'
 src,srcn=table(el,typ,i,j)
 for ng in [80,160,320,640]:
  c=base(el,{i:1e10},1e-6,5,1e3)
  c['phase_grid']['energy_points']=ng;c['electron_initial']=dict(kind='energy_table',density_cm3=1000,energy_form='probability',energy_distribution_file=str(beam(E0)))
  dis=masks(el,typ,[ident])
  if j: dis+=list({'CE:'+r['final']+'->'+r['initial'] for r in atom(el,'electron_cross_sections') if r['kind']==typ})
  c['processes'].update(disabled_ids=dis,electron_bound_bound=bool(j),electron_ionization=not j)
  m=new(f'{el}_{proc}_{E0:g}_grid{ng}',c)
  k=next(k for k,r in enumerate(m.channels) if r['id']==ident)
  gap=m.internal[m.channels[k]['j']]-m.internal[m.channels[k]['i']]
  xs=src.copy()
  if j and src[0,1]==0:xs[:,0]+=gap-src[0,0]
  E=m.ge.e; F=m.F[0].sum(axis=1)
  cf=continuous_triangular(xs,gap,E0)*1e13
  m.solve();a,b=m.snapshots[0],m.snapshots[-1]
  rate=a['events'][0,k];ev=b['integral'][0,k]
  row=dict(species=el,process=proc,beam_energy_eV=E0,energy_grid=ng,threshold_eV=gap,above_threshold_fraction=F[E>=gap].sum()/F.sum(),
   physically_supplied_E_min_eV=E0-.05,physically_supplied_E_max_eV=E0+.05,represented_E_min_eV=E[F>0].min(),represented_E_max_eV=E[F>0].max(),beam_mean_eV=F@E/F.sum(),
   rate_continuous_EEDF_cm3_s=cf,rate_independent_on_phase_grid_cm3_s=(F@sref(E,xs,gap))*1e10,rate_model_cm3_s=rate,
   rate_relative_error_vs_continuous=rate/cf-1 if cf else None,events_cm3=ev,other_process_events_cm3=b['integral'][0].sum()-ev)
  rows.append(row);print('GRID',row,flush=True)
write(O/'electron_impact_grid_convergence.csv',rows)
fig,axs=plt.subplots(1,2,figsize=(9,3.8),layout='constrained')
for names,g in [('relative',axs[0]),('below',axs[1])]:
 for key in dict.fromkeys((r['species'],r['process'],r['beam_energy_eV']) for r in rows):
  rr=[r for r in rows if (r['species'],r['process'],r['beam_energy_eV'])==key]
  if (rr[0]['rate_continuous_EEDF_cm3_s']>0)!=(names=='relative'):continue
  t=[r['rate_relative_error_vs_continuous']*100 if names=='relative' else r['rate_model_cm3_s'] for r in rr]
  g.plot([r['energy_grid'] for r in rr],t,'o-',label=' '.join(map(str,key)))
 g.axhline(0,color='.35',lw=.8);g.set(xlabel='Electron energy grid nodes',ylabel='% vs continuous EEDF' if names=='relative' else 'Spurious events per cm³ s',xticks=[80,160,320,640]);g.legend(frameon=False,fontsize=7)
fig.savefig(O/'electron_impact_grid.png',dpi=220);fig.savefig(O/'electron_impact_grid.pdf')

# Automatic basis on an isolated radiative cascade and an isolated strongly enabled electron transition.
for name in ['H_3d_cascade','H_excitation_11.5_1e+10']:
 c=json.loads((CFG/f'{name}.json').read_text(encoding='utf8'));umm=[]
 for mode in ('all','auto'):
  q=copy.deepcopy(c);q['level_selection'].update(mode=mode)
  m=new(f'{name}_basis_{mode}',q);m.solve()
  history=np.stack([s['n'][0] for s in m.snapshots]);integral=np.stack([s['integral'][0] for s in m.snapshots]);t=np.array([s['time_s'] for s in m.snapshots])
  umm.append((history,integral,t,int(m.selection.active.sum()),m.selection.restarts))
 a,b=umm
 write(O/f'{name}_basis_history_comparison.csv',[dict(time_s=t,all_events_cm3=float(a[1][i].sum()),auto_events_cm3=float(b[1][i].sum()),peak_population_diff_cm3=float(abs(a[0][i]-b[0][i]).max()),peak_event_count_diff_cm3=float(abs(a[1][i]-b[1][i]).max())) for i,t in enumerate(a[2])])
 print('BASIS',name,a[3:],b[3:],'max n difference',float(abs(a[0]-b[0]).max()),'max events difference',float(abs(a[1]-b[1]).max()),flush=True)
