from pathlib import Path
import copy,csv,json,math,sys,traceback
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.constants import e as EV_SI,m_e
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path(__file__).resolve().parent
X=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else O.parents[1]/'validation_source'/'exact'
sys.path.insert(0,str(X/'src'))
from mixture_kinetics import MixtureSlab,EV,HPLANCK,progress_from_config
from atomic_database import HC_EV_CM
CFG=O/'configs'; CFG.mkdir(exist_ok=True)
def load(p):
 with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=';'))
def write(p,rows):
 if rows:
  with open(p,'w',encoding='utf-8',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def atom(el,packet):
 return load(X/f'data/elements/{el}/{el}_0_n9/{packet}.csv')
def base(el,initial,stop,samples=6,ne=0):
 c=json.loads((X/'configs/study_01_decay.json').read_text(encoding='utf-8-sig'))
 c.pop('gas');c['initial_cm3']=initial
 c['atomic_data'].update(species=[el],local_tables=True,element_directory=str(X/'data/elements'),prepared_directory=str(X/'data/elements'),cache_directory=str(X/'cache/atomic_sources'))
 c['chemistry'].update(directory=str(X/'data/reactions'),components_directory=str(X/'data/components'))
 c['processes']={k:False for k in c['processes'] if k!='disabled_ids'};c['processes']['disabled_ids']=[]
 c['electron_initial']['density_cm3']=ne;c['heavy_initial']={el:{'Ti_K':300.}}
 c['phase_grid'].update(energy_max_eV=100,energy_points=160,angular_points=4)
 c['heavy_phase_grid'].update(energy_max_eV=10,energy_points=20,angular_points=4)
 c['radiation'].update(continuum_points=50,line_points=13,angular_points=2)
 c['solver'].update(t_end_s=stop,max_step_s=stop/(samples-1)*1.01,min_step_s=1e-25,samples=samples)
 c['progress']['mode']='off'
 return c
def new(name,c):
 (CFG/f'{name}.json').write_text(json.dumps(c,indent=2,ensure_ascii=False),encoding='utf8')
 return MixtureSlab(c,X/'configs',progress_from_config(c,'off'))
def masks(el,kind,keep):
 xs=atom(el,'electron_cross_sections')
 return sorted({('ION:'+r['initial']) if kind=='electron_ionization' else ('CE:'+r['initial']+'->'+r['final']) for r in xs if r['kind']==kind }-set(keep))
def table(el,kind,initial,final=None):
 rows=[r for r in atom(el,'electron_cross_sections') if r['kind']==kind and r['initial']==initial and (final is None or r['final']==final)]
 return np.array(sorted((float(r['energy_eV']),float(r['sigma_cm2'])) for r in rows)),rows[0]['source']
def sref(e,t,gap):
 return np.where(e>=gap,np.interp(e,t[:,0],t[:,1],left=0,right=0)*np.sqrt(2*e*EV_SI/m_e)*100,0)
def energy_grid(m,s):
 f=s['F'][0];p=s['P'][0]
 return f.sum(axis=1)@m.ge.e, sum(p[j].sum(axis=1)@m.gh[state['element']].e for j,state in enumerate(m.states)),s['n'][0]@m.internal
def nqs(m,s):
 f=s['F'][0].sum(); p=s['P'][0].sum()
 return p, s['n'][0]@m.charges-f,f,min(float(s['F'].min()),float(s['P'].min()))
def execute_rad():
 output=[]
 for name,decs,init in [('H_2p_decay',[('L003','L001')],'L003'),('H_3d_cascade',[('L006','L003'),('L003','L001')],'L006'),('He_2p_decay',[('L005','L001')],'L005')]:
  el=name.split('_')[0];I=lambda k:f'{el}_0:{k}'; rows=atom(el,'lines')
  pair=[next(r for r in rows if r['upper']==I(u) and r['lower']==I(l)) for u,l in decs]
  a=[float(r['A_s']) for r in pair];tend=7/a[0]
  c=base(el,{I(init):1e8},tend,81)
  c['processes'].update(spontaneous=True,disabled_ids=['A:'+r['id'] for r in rows if r not in pair]);c['solver']['max_step_s']=tend/80*1.0001
  m=new(name,c);m.solve()
  expr=[]
  for s in m.snapshots:
   t=s['time_s']; n=s['n'][0]; N=1e8;nU=N*np.exp(-a[0]*t)
   nI=N*a[0]/(a[1]-a[0])*(np.exp(-a[0]*t)-np.exp(-a[1]*t)) if len(a)==2 else 0
   low=N-nU-nI
   levels=[m.index[pair[0]['upper']]]+([m.index[pair[0]['lower']]] if nI or len(a)==2 else [])+[m.index[pair[-1]['lower']]]
   target=np.array([nU]+([nI] if len(a)==2 else [])+[low]);ev=s['integral'][0];nuc,q,ne,pmin=nqs(m,s)
   photon=sum(ev[m.channels.index(next(k for k in m.channels if k['id']=='A:'+r['id']))] for r in pair)
   field_photon=float((s['field']['emission'][0]/(HPLANCK*m.nu))@m.w)
   analytic_photon=float(np.sum([a[x]*target[x] for x in range(len(a))]))
   eu,hu,iu=energy_grid(m,s);init_eu,init_hu,init_iu=energy_grid(m,m.snapshots[0])
   photons_eV=sum(s['integral'][0,k]*(m.internal[r['i']]-m.internal[r['j']]) for k,r in enumerate(m.channels))
   row=dict(case=name,time_s=t,model_upper=n[levels[0]],reference_upper=nU,model_intermediate=(n[levels[1]] if len(a)==2 else 0),reference_intermediate=nI,model_ground=n[levels[-1]],reference_ground=low,
      photon_events_cm3=photon,photon_events_ref_cm3=(N-nU)+(low if len(a)==2 else 0),photon_rate_from_spectrum_cm3_s=field_photon,photon_rate_ref_cm3_s=analytic_photon,
      max_population_abs_err_fraction=float(max(abs(n[levels]-target))/N),nuclei_abs_err_cm3=nuc-N,charge_abs_err_cm3=q,nonnegative_min=pmin,
      overall_energy_eV_cm3=eu+hu+iu-init_eu-init_hu-init_iu+photons_eV)
   expr.append(row);output.append(row)
  native=m.export(O/'native'/name)
  print(name,'A',a,'err',max(y['max_population_abs_err_fraction'] for y in expr),'photon',expr[-1]['photon_events_cm3'],'quality',native['kinetic_status'],flush=True)
 write(O/'radiative_decay_timeseries.csv',output)
 fig,axs=plt.subplots(1,3,figsize=(11,3.8),layout='constrained')
 for ax,name in zip(axs,dict.fromkeys(r['case'] for r in output)):
  rr=[x for x in output if x['case']==name];t=np.array([x['time_s'] for x in rr])*1e9
  for k,col in [('upper','#34568b'),('intermediate','#d17f2b'),('ground','#236a4b')]:
   if k=='intermediate' and 'cascade' not in name:continue
   ax.plot(t,[x['reference_'+k]/1e8 for x in rr],color=col,label=k)
   ax.plot(t[::5],[x['model_'+k]/1e8 for x in rr[::5]],'o',color=col,ms=3,mfc='white')
  ax.set(xlabel='Time (ns)',ylabel='Population / initial population',title=name.replace('_',' '));ax.legend(frameon=False)
 fig.savefig(O/'radiative_decay.png',dpi=220);fig.savefig(O/'radiative_decay.pdf')
def beam(e,half=.05):
 p=CFG/f'beam_{e:g}eV.csv';p.write_text(f'energy_eV;P_per_eV\n{e-half};0\n{e};1\n{e+half};0\n')
 return p
def run_impact():
 rows=[];phase=[];error=[]
 for el,jtag,below_exc,above_exc,below_ion,above_ion in [('H','L003',9,11.5,12.5,30),('He','L005',20.5,22.5,23.5,40)]:
  i=f'{el}_0:L001';j=f'{el}_0:{jtag}';levels={r['id']:float(r['energy_cm1'])*HC_EV_CM for r in atom(el,'levels')}
  for proc,tests in [('excitation',[below_exc,above_exc]),('ionization',[below_ion,above_ion,'maxwell'])]:
   typ='electron_'+proc; ident=f'CE:{i}->{j}' if proc=='excitation' else f'ION:{i}'
   src,sname=table(el,typ,i,j if proc=='excitation' else None)
   for e in tests:
    for den in ([1e8,1e10,1e12] if proc=='excitation' else [1e10]):
     name=f'{el}_{proc}_{e}_{den:.0e}'
     try:
      c=base(el,{i:den},1e-7 if den<1e12 else 1e-8,6,1e3)
      if e=='maxwell':c['electron_initial'].update(Te_eV=5.)
      else:c['electron_initial']=dict(kind='energy_table',density_cm3=1e3,energy_form='probability',energy_distribution_file=str(beam(e)))
      keys=masks(el,typ,[ident]);c['processes'].update(disabled_ids=keys,electron_bound_bound=proc=='excitation',electron_ionization=proc=='ionization')
      if proc=='excitation':
       allx=atom(el,'electron_cross_sections')
       c['processes']['disabled_ids']+=list({'CE:'+r['final']+'->'+r['initial'] for r in allx if r['kind']==typ})
      m=new(name,c);k=next(k for k,r in enumerate(m.channels) if r['id']==ident)
      lo,hi=(m.channels[k][x] for x in ('i','j'));gap=m.internal[hi]-m.internal[lo]
      rawref=sref(m.ge.e,src,gap)
      effective=src.copy()
      if proc=='excitation' and src[0,1]==0:effective[:,0]+=gap-src[0,0]
      ref=sref(m.ge.e,effective,gap)
      f=m.F[0].sum(axis=1); Emean=f@m.ge.e/f.sum()
      rref=float(f@ref*den)
      support=m.ge.e[f>0];outside_source=float(f[(m.ge.e>=gap)&((m.ge.e<src[0,0])|(m.ge.e>src[-1,0]))].sum()/f.sum())
      m.solve();a,b=m.snapshots[0],m.snapshots[-1];delta=b['n'][0]-a['n'][0]
      N0,Q0,ne0,_=nqs(m,a);N1,Q1,ne1,pmin=nqs(m,b)
      E0,E1=energy_grid(m,a),energy_grid(m,b);ev=b['integral'][0,k]
      mult=2 if proc=='ionization' else 1
      reference_deposit=np.zeros_like(f)
      if rref>0:
       for Ei,w in zip(m.ge.e,f*ref):
        if not w:continue
        eo=(Ei-gap)/mult
        k0=int(np.clip(np.searchsorted(m.ge.e,eo)-1,0,len(f)-2))
        q0=np.clip((eo-m.ge.e[k0])/(m.ge.e[k0+1]-m.ge.e[k0]),0,1)
        reference_deposit[k0:k0+2]+=w*mult*np.array([1-q0,q0])
       reference_deposit*=ev/(f@ref)
       fchange=b['F'][0].sum(axis=1)-f
       target_change=reference_deposit-ev*f*ref/(f@ref)
       secondary_L1=float(abs(fchange-target_change).sum()/max(ev,1e-200))
      else:secondary_L1=0.
      row=dict(case=name,species=el,process=proc,distribution='Maxwellian Te=5 eV' if e=='maxwell' else 'triangular table',nominal_energy_eV=e,gas_cm3=den,beam_cm3=ne0,phase_mean_eV=Emean,phase_min_eV=support.min(),phase_max_eV=support.max(),phase_above_threshold_fraction=float(f[m.ge.e>=gap].sum()/f.sum()),above_threshold_outside_source_fraction=outside_source,threshold_eV=gap,source_first_eV=src[0,0],source_last_eV=src[-1,0],sigma_source=sname,compiled_channels=len(m.channels),
        initial_events_model_cm3_s=a['events'][0,k],initial_events_from_independent_xs_fold_cm3_s=rref,initial_events_unshifted_source_fold_cm3_s=float(f@rawref*den),
        final_events_cm3=ev,target_gain_cm3=delta[hi],reactant_loss_cm3=-delta[lo],electron_gain_cm3=ne1-ne0,expected_electron_gain_cm3=(mult-1)*ev,
        nuclear_error_cm3=N1-N0,charge_error_cm3=Q1-Q0,kinetic_electron_change_eV_cm3=E1[0]-E0[0],kinetic_heavy_change_eV_cm3=E1[1]-E0[1],internal_change_eV_cm3=E1[2]-E0[2],
        energy_abs_residual_eV_cm3=sum(E1)-sum(E0),phase_projection_L1_over_event=secondary_L1,min_phase=pmin,seconds=m.end,attempts=m.steps,rejections=m.rejected,data_issues=' | '.join(sorted(m.data_issues)))
      rows.append(row)
      for en,ff,fu,pg in zip(m.ge.e,f,b['F'][0].sum(axis=1),reference_deposit):phase.append(dict(case=name,energy_eV=en,initial_electrons_cm3=ff,final_electrons_cm3=fu,frozen_step_products_cm3=pg))
      print(name,'model/ref rates',a['events'][0,k],rref,'evt',ev,'closed energy',row['energy_abs_residual_eV_cm3'],flush=True)
      if name in ('H_ionization_30_1e+10','He_ionization_40_1e+10'):
       m.export(O/'native'/name)
     except Exception as exc:
      raise
 write(O/'electron_impact_summary.csv',rows);write(O/'electron_impact_phase_profiles.csv',phase);write(O/'impact_failures.csv',error)
 fig,axes=plt.subplots(1,2,figsize=(9,3.8),layout='constrained')
 for ax,el in zip(axes,['H','He']):
  rr=[r for r in rows if r['species']==el and r['gas_cm3']==1e10 and r['distribution']!='Maxwellian Te=5 eV']
  for proc,col in [('excitation','#34568b'),('ionization','#ac5325')]:
   sel=[r for r in rr if r['process']==proc]
   if not sel:continue
   x=[r['phase_mean_eV'] for r in sel]
   ax.scatter(x,[r['initial_events_model_cm3_s'] for r in sel],facecolors='none',edgecolors=col,s=70,label=proc+' model')
   ax.scatter(x,[r['initial_events_from_independent_xs_fold_cm3_s'] for r in sel],color=col,s=15,label=proc+' independent')
  ax.set(xlabel='Initial mean electron energy (eV)',ylabel='Initial event rate (cm⁻³ s⁻¹)',title=el);ax.legend(frameon=False,fontsize=8)
 fig.savefig(O/'electron_impact.png',dpi=220);fig.savefig(O/'electron_impact.pdf')

if __name__=='__main__':
 arg=sys.argv[2] if len(sys.argv)>2 else 'all'
 if arg in ('rad','all'): execute_rad()
 if arg in ('impact','all'): run_impact()
