from validate_atomic import *
from scipy.constants import c as C_M_S,atomic_mass,pi

def detailed():
 rows=[]
 for el,tag in [('H','L003'),('He','L005')]:
  i,j=f'{el}_0:L001',f'{el}_0:{tag}'
  lev={r['id']:r for r in atom(el,'levels')}
  ga,gb=(float(lev[k]['g']) for k in (i,j)); gap=(float(lev[j]['energy_cm1'])-float(lev[i]['energy_cm1']))*HC_EV_CM
  xs,sname=table(el,'electron_excitation',i,j); xs=xs.copy()
  if xs[0,1]==0: xs[:,0]+=gap-xs[0,0]
  def exact(T):
   x=xs[:,0]; sig=xs[:,1]; pref=2/math.sqrt(pi)*T**-1.5*math.sqrt(2*EV_SI/m_e)*100
   def integrate(k):
    pieces=[quad(lambda E:(a+(b-a)*(E-l)/(u-l))*E*math.exp(-(E-k)/T), l,u,epsabs=1e-50,epsrel=1e-10)[0] for l,u,a,b in zip(x[:-1],x[1:],sig[:-1],sig[1:])]
    return pref*math.fsum(pieces)*(ga/gb if k else 1)
   return integrate(0),integrate(gap)
  for n in (80,160,320):
   T=5.;ru,rd=exact(T);ratio=gb/ga*math.exp(-gap/T)
   c=base(el,{i:1e10,j:1e10*ratio},1e-6,5,1e3)
   c['phase_grid']['energy_points']=n;c['electron_initial']['Te_eV']=T
   fkey,bkey=f'CE:{i}->{j}',f'CE:{j}->{i}'
   c['processes'].update(electron_bound_bound=True,disabled_ids=masks(el,'electron_excitation',[fkey])+list({'CE:'+r['final']+'->'+r['initial'] for r in atom(el,'electron_cross_sections') if r['kind']=='electron_excitation'}-{bkey}))
   m=new(f'{el}_detail_{n}',c);k,l=(next(v for v,r in enumerate(m.channels) if r['id']==name) for name in (fkey,bkey))
   m.solve();a,b=m.snapshots[0],m.snapshots[-1]
   ku=a['events'][0,k]/1e13;kd=a['events'][0,l]/(1e13*ratio);ng=b['n'][0,m.index[j]]
   row=dict(species=el,energy_grid=n,Te_eV=T,gap_eV=gap,up_ref_cm3_s=ru,down_ref_cm3_s=rd,up_model_cm3_s=ku,down_model_cm3_s=kd,boltzmann_ratio=ratio,continuous_rate_ratio=ru/rd,discrete_rate_ratio=ku/kd,discrete_relative_defect=(ku/kd)/ratio-1,net_excited_change_cm3=ng-1e10*ratio,up_minus_down_events_cm3=b['integral'][0,k]-b['integral'][0,l],native_scope='initial Boltzmann state evolution, not global LTE or long-time equilibrium')
   rows.append(row);print('DB',row,flush=True)
 write(O/'detailed_balance.csv',rows)

def rr():
 out=[]
 for el in ['H','He']:
  try:
   i=f'{el}_0:L001'
   c=base(el,{el+'+':1e9},.02,6,1e9)
   c['phase_grid'].update(energy_points=64,energy_max_eV=20);c['heavy_phase_grid']['energy_points']=24
   c['electron_initial']['Te_eV']=1
   c['processes'].update(radiative_recombination=True,disabled_ids=['RR:'+r['id'] for r in atom(el,'levels') if r['id']!=i])
   if el=='He':
    p=X/'data/elements/He/He_1_n9/levels.csv'
    c['processes']['disabled_ids']+=['RR:'+r['id'] for r in load(p)]
   m=new(el+'_radiative_recombination',c);k=next(k for k,r in enumerate(m.channels) if r['id']=='RR:'+i)
   rows=[r for r in m.cont if r['rr']==k];assert len(rows)==1
   row=rows[0];j=row['j'];gg=m.gh[el];state0=m.states[row['i']];state1=m.states[j]
   f=m.F[0].ravel();p=m.P[0,j].ravel()
   v1=np.asarray(m.ge.vz).ravel()/100; p1=np.asarray(m.ge.vperp).ravel()/100
   v2=np.asarray(gg.vz).ravel()/100; p2=np.asarray(gg.vperp).ravel()/100
   az=2*pi*(np.arange(2)+.5)/2
   vsq=(v1[:,None,None]-v2[None,:,None])**2+p1[:,None,None]**2+p2[None,:,None]**2-2*p1[:,None,None]*p2[None,:,None]*np.cos(az)[None,None,:]
   mass=state1['mass_u']*atomic_mass;mu=m_e*mass/(m_e+mass)
   rel_e=mu*vsq/(2*EV_SI);ph=row['threshold']+rel_e
   xs=row['table'];sigma=np.interp(ph,xs[:,0],xs[:,1],left=0,right=0)
   speed=np.sqrt(vsq);sv=state0['g']/state1['g']*(ph*EV_SI/(mu*C_M_S*speed))**2*sigma*speed*100
   ref=float(np.sum(f[:,None]*p[None,:]*sv.mean(axis=-1)))
   m.solve();a,b=m.snapshots[0],m.snapshots[-1]
   ev=b['integral'][0,k];E0,E1=energy_grid(m,a),energy_grid(m,b);N0,Q0,ne0,_=nqs(m,a);N1,Q1,ne1,pmin=nqs(m,b)
   photons_flux=[float((s['field']['emission'][0]/(HPLANCK*m.nu))@m.w) for s in m.snapshots]
   rowout=dict(case=el,Milne_source=m.channels[k]['source'],model_initial_rate_cm3_s=a['events'][0,k],independent_initial_rate_cm3_s=ref,model_final_rate_cm3_s=b['events'][0,k],event_density_cm3=ev,
    neutral_gain_cm3=b['n'][0,row['i']]-a['n'][0,row['i']],ion_loss_cm3=a['n'][0,j]-b['n'][0,j],electron_loss_cm3=ne0-ne1,
    initial_spectral_photon_rate_cm3_s=photons_flux[0],final_spectral_photon_rate_cm3_s=photons_flux[-1],time_integrated_photons_trapezoid_cm3=float(np.trapezoid(photons_flux,[s['time_s'] for s in m.snapshots])),
    nuclei_error_cm3=N1-N0,charge_error_cm3=Q1-Q0,particle_energy_change_eV_cm3=sum(E1)-sum(E0),emitted_energy_eV_cm3=-b['photon_work']/EV/m.dz,
    model_report_energy_error_eV_cm3=b['energy']/EV/m.dz,min_phase=pmin,issues='; '.join(sorted(m.data_issues)))
   print('RR',rowout,flush=True);out.append(rowout);m.export(O/'native'/f'{el}_radiative_recombination')
  except Exception as exc:
   raise
 write(O/'radiative_recombination.csv',out)
if __name__=='__main__':
 if len(sys.argv)<3 or sys.argv[2]=='detailed':detailed()
 if len(sys.argv)<3 or sys.argv[2]=='rr':rr()
