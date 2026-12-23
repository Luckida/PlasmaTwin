from validate_atomic import *

p=CFG/'phase_directed_continuous.csv'
p.write_text('energy_eV;mu;probability_per_eV_mu\n'+''.join(f'{E};{u};{(1+0.9*u)/200:.12g}\n' for E in [0,100] for u in [-1,1]),encoding='utf8')
rows=[]
for kind in ('excitation','ionization'):
 i='H_0:L001';j='H_0:L003';ident='CE:'+i+'->'+j if kind=='excitation' else 'ION:'+i
 cfg=base('H',{i:1e10},1e-6,5,1e3)
 cfg['electron_initial']=dict(kind='phase_table',density_cm3=1000,distribution_file=str(p))
 dis=masks('H','electron_'+kind,[ident])
 if kind=='excitation':dis+=list({'CE:'+r['final']+'->'+r['initial'] for r in atom('H','electron_cross_sections') if r['kind']=='electron_excitation'})
 cfg['processes'].update(disabled_ids=dis,electron_bound_bound=kind=='excitation',electron_ionization=kind=='ionization')
 m=new('H_directed_'+kind,cfg);m.solve()
 a,b=m.snapshots[0],m.snapshots[-1];k=next(k for k,r in enumerate(m.channels) if r['id']==ident)
 def moments(s):
  e=float((s['F'][0]*m.ge.mass*m.ge.vz).sum())
  h=sum(float((s['P'][0,v]*m.gh[state['element']].mass*m.gh[state['element']].vz).sum()) for v,state in enumerate(m.states))
  return e,h
 Ea,Ha=moments(a);Eb,Hb=moments(b);ev=b['integral'][0,k];ev_rate=a['events'][0,k]
 ref=sref(m.ge.e,*[table('H','electron_'+kind,i,j if kind=='excitation' else None)[0],m.internal[m.channels[k]['j']]-m.internal[m.channels[k]['i']]])
 if kind=='excitation':
  tab=table('H','electron_excitation',i,j)[0];gap=m.internal[m.index[j]]-m.internal[m.index[i]];tab[:,0]+=gap-tab[0,0];ref=sref(m.ge.e,tab,gap)
 approx=-float((a['F'][0]*ref[:,None]*m.ge.mass*m.ge.vz).sum()/(a['F'][0]*ref[:,None]).sum()*ev)
 r=dict(case=kind,event_cm3=ev,initial_electron_pz_g_cm2_s=Ea,change_electron_pz_g_cm2_s=Eb-Ea,change_heavy_pz_g_cm2_s=Hb-Ha,total_pz_change_g_cm2_s=(Eb+Hb)-(Ea+Ha),independent_frozen_removed_beam_pz_g_cm2_s=approx,
  electron_energy_change_eV_cm3=energy_grid(m,b)[0]-energy_grid(m,a)[0],heavy_energy_change_eV_cm3=energy_grid(m,b)[1]-energy_grid(m,a)[1],internal_energy_change_eV_cm3=energy_grid(m,b)[2]-energy_grid(m,a)[2])
 rows.append(r);print(r,flush=True)
write(O/'electron_impact_directional_momentum.csv',rows)
