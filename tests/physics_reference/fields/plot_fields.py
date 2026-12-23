from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).parent
def read(n):return np.genfromtxt(p/n,names=True,delimiter=',',dtype=None,encoding='utf-8')
def save(f,n):
 for e in ('pdf','png'):f.savefig(p/f'{n}.{e}',dpi=300)
 plt.close(f)
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.grid':True,'grid.alpha':.22})
d=read('prescribed.csv')
fig,axs=plt.subplots(1,2,figsize=(8,3.8),layout='constrained')
for j,(v,ref,title) in enumerate([('e_v_cm_s','analytic_du_e_cm_s','Electrons'),('p_v_cm_s','analytic_du_p_cm_s','H$^+$ ions')]):
 a=axs[j]
 for k,col in [('base','tab:blue'),('reversed','tab:red')]:
  r=d[d['run']==k];a.plot(r['t_s']*1e12,r[ref]/100,'-',color=col,label='Analytic (+E)' if k=='base' else 'Analytic (−E)');a.plot(r['t_s']*1e12,r[v]/100,'o',mfc='none',color=col,label='Model')
 a.set(xlabel='Time [ps]',ylabel='Longitudinal velocity [m s$^{-1}$]',title=title);a.legend(fontsize=8,frameon=False)
save(fig,'prescribed_velocity')
if (p/'plasma_oscillations.csv').exists():
 d=read('plasma_oscillations.csv'); f,a=plt.subplots(figsize=(6,3.7),layout='constrained')
 for name in np.unique(d['run']):
  r=d[d['run']==name];a.plot(r['t_over_period'],r['perturbation_differential_E_V_cm']/r['perturbation_differential_E_V_cm'][0],label=name)
 a.plot(r['t_over_period'],r['cold_reference_normalized'],'k--',lw=1,label='Cold longitudinal limit')
 a.set(xlabel=r'Time / cold plasma period',ylabel=r'Differential field mode / initial amplitude')
 a.legend(frameon=False);save(f,'poisson_plasma_oscillations')
if (p/'neutral_slab_profiles.csv').exists():
 d=read('neutral_slab_profiles.csv');f,aa=plt.subplots(1,2,figsize=(8,3.7),layout='constrained',sharey=True)
 for a,name in zip(aa,('prescribed','poisson')):
  r=d[d['run']==name]; r=r[r['time_s']==r['time_s'].max()]
  a.plot(r['x_cm'],r['n_e_cm3']/1e8,label='Electrons');a.plot(r['x_cm'],r['n_p_cm3']/1e8,label='Protons')
  a.set(xlabel='Position [cm]',title='Zero prescribed field' if name=='prescribed' else 'Self-consistent Poisson field')
  a.legend(frameon=False)
 aa[0].set_ylabel(r'Density [$10^8$ cm$^{-3}$]');save(f,'neutral_slab_density_final')
if (p/'poisson_static.csv').exists():
 d=read('poisson_static.csv');d=d[(d['case']=='sine_charge') & (d['cells']>=8)]
 f,a=plt.subplots(figsize=(5.8,3.8),layout='constrained')
 a.loglog(d['cells'],100*d['continuum_analytic_E_relative_error'],'o-',label='Numerical Poisson vs continuum')
 a.loglog(d['cells'],100*d['continuum_analytic_E_relative_error'][-1]*(d['cells'][-1]/d['cells'])**2,'k--',lw=1,label=r'$N_z^{-2}$')
 a.axhline(1,color='tab:red',lw=1,ls=':',label='1% acceptance')
 a.set(xlabel=r'Axial cells $N_z$',ylabel='Maximum relative electric field error [%]')
 a.legend(frameon=False);save(f,'poisson_static_convergence')
if (p/'compact_grid/plasma_oscillations.csv').exists():
 main=read('plasma_oscillations.csv'); mini=read('compact_grid/plasma_oscillations.csv')
 f,aa=plt.subplots(1,2,figsize=(10,3.8),layout='constrained',sharey=True)
 names={'coarse':r'$\Delta t_{max}=T_{pe}/52$','finer_t':r'$\Delta t_{max}=T_{pe}/104$','finer_z':r'$N_z=48$, finer step',
        'compact_Nz24':r'$N_z=24$','compact_Nz48':r'$N_z=48$'}
 for a,d,title in zip(aa,(main,mini),('Main phase grid','Independent axial refinement (compact phase grid)')):
  for name in np.unique(d['run']):
   r=d[d['run']==name];a.plot(r['t_over_period'],r['perturbation_differential_E_V_cm']/r['perturbation_differential_E_V_cm'][0],label=names.get(name,name))
  a.plot(r['t_over_period'],r['cold_reference_normalized'],'k--',lw=1,label='Cold limit')
  a.set(xlabel=r'Time / cold plasma period',title=title);a.legend(frameon=False,fontsize=8,loc='lower center',bbox_to_anchor=(.5,1.08),ncol=2)
 aa[0].set_ylabel('Differential electric-field mode / initial amplitude')
 save(f,'poisson_temporal_and_spatial_check')
