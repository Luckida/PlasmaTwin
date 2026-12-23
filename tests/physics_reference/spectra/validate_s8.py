"""Stage 8: original transitions, prescribed populations, and reopened CLI data."""
import csv, json, os, sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy.constants import c,h,k,atomic_mass
from scipy.linalg import expm
from scipy.special import voigt_profile
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).parent.resolve()
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else out.parents[1]/'validation_source'/'exact'
sys.path.insert(0,str(root/'src'))
from line_diagnostics import LineDiagnostics
from probe_spectrum import Probe
from result_store import ResultData
def rows(p,sep=';'):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def save(p,ds):
 with (out/p).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(ds[0]));w.writeheader();w.writerows(ds)
wanted=[('Hα','H',656.3),('Hβ','H',486.1),('He I 1083','He',1083.),('He I 587.6','He',587.6),('He I 706.5','He',706.5),('O I 777.4','O',777.4),('O I 844.6','O',844.6)]
def pack(e):return root/'data/elements'/e/f'{e}_0_n9'
def testsave(stage,ident,test,actual,expected,rtol=1e-7,atol=0.):
 err=abs(actual-expected);passed=np.isfinite(err) and err<=atol+rtol*abs(expected)
 checks.append(dict(stage=stage,line_id=ident,test=test,actual=actual,expected=expected,abs_error=err,rtol=rtol,atol=atol,status='PASS' if passed else 'FAIL'))
def note(stage,ident,test,status):
 checks.append(dict(stage=stage,line_id=ident,test=test,actual='',expected='',abs_error='',rtol='',atol='',status=status))
checks=[]; available=[]; native=[]
for name,e,lam in wanted:
 lines=rows(pack(e)/'lines.csv'); nearest=sorted(lines,key=lambda x:abs(float(x['wavelength_nm'])-lam))
 sel=[i for i in lines if abs(float(i['wavelength_nm'])-lam)<.35]
 if not sel:note('inventory',name,'native transition availability','NOT IMPLEMENTED')
 for r in sel or nearest[:1]:
  available.append(dict(family=name,requested_nm=lam,wavelength_nm=r['wavelength_nm'],id=r['id'],A_s=r['A_s'],lower=r['lower'],upper=r['upper'],source=r['source'],status='AVAILABLE' if sel else 'NOT IMPLEMENTED (nearest unrelated recorded here)'))
  if sel:native.append((name,r))
save('line_inventory.csv',available)
kin=ResultData(out/'kinetic')
led=LineDiagnostics(kin)
missing=[r['id'] for _,r in native if 'A:'+r['id'] not in led.by_id]
assert not missing,missing
SC=c*100; HH=h*1e7; MM=atomic_mass*1e3; KK=k*1e7
class Fake:
 def __init__(self,line,nlo,nup,L,T,u):
  self.states=list(kin.states); self.reactions=kin.reactions
  self.meta={'reaction_bank':kin.meta['reaction_bank'],'config':{'thickness_cm':L,'radiation':{'Tn_K':T}}}
  N=len(self.states); a=np.zeros((1,1,N))
  for j,s in enumerate(self.states):
   if s['id']==line['lower']:a[0,0,j]=nlo
   if s['id']==line['upper']:a[0,0,j]=nup
  mass=float(led.states[line['upper']]['mass_u'])*MM
  v=u+np.array([-1.,1.])*np.sqrt(KK*T/mass)
  # 2 energies, ±z angular nodes. Each populated level uses two bins at analytic ± thermal spread.
  E=mass*v*v/(2*1.602176634e-12)
  H=np.zeros((1,1,N,2,2)); idx=np.where(v>0,1,0)
  for j in range(2):H[:,:,:,j,idx[j]]=a/2
  self.d={'n_cm3':a,'heavy_cm3':H,'heavy_energy_eV':E,'heavy_mu':np.array([-1.,1.]),'time_s':np.array([0.]),'position_cm':np.array([L/2])}
 def __getitem__(self,k):return self.d[k]
profiles=[]; summary=[]
for name,r in native:
 ident='A:'+r['id']; line=led.by_id[ident]
 wave0=float(line['wavelength_nm']); nu0=SC*1e7/wave0
 mass=float(led.states[line['upper']]['mass_u'])*MM
 g=float(led.states[line['upper']]['g'])/float(led.states[line['lower']]['g'])
 A=float(r['A_s']); L=2.; T=6500.; density_lo=2e10; density_hi=3e6; u=0.
 f=Fake(line,density_lo,density_hi,L,T,u); a=LineDiagnostics(f)
 P=a.profile(ident); w=P['wavelength_nm']; J=P['emission_W_cm2_sr_nm']; tau=P['tau']; D=-np.expm1(-tau)
 exactJ=density_hi*A*h*nu0*L/(4*np.pi)
 exactEWthin=(g*density_lo-density_hi)*A*(SC/nu0)**2/(8*np.pi)*L*SC/nu0**2*1e7
 I=np.trapezoid(J,w); tau_int=np.trapezoid(tau,w); ew=np.trapezoid(D,w)
 testsave('fixed',ident,'Einstein integral radiance (W cm^-2 sr^-1)',I,exactJ)
 testsave('fixed',ident,'integral tau versus independent thin EW coefficient (nm)',tau_int,exactEWthin)
 testsave('fixed',ident,'density x2 upper: integrated radiance',LineDiagnostics(Fake(line,density_lo,2*density_hi,L,T,u)).series(ident,'intensity')[0],2*I)
 testsave('fixed',ident,'profile unit-area after conversion lambda to Hz',np.trapezoid((J/(SC*1e7/w**2)/exactJ)[::-1],(SC*1e7/w)[::-1]),1.)
 lp=LineDiagnostics(Fake(line,density_lo,density_hi,2*L,T,u)).profile(ident)
 testsave('fixed',ident,'path x2: radiance',np.trapezoid(lp['emission_W_cm2_sr_nm'],lp['wavelength_nm']),2*I)
 testsave('fixed',ident,'path x2: optical depth',lp['tau'].max(),2*tau.max())
 testsave('fixed',ident,'path x2: nonlinear EW',np.trapezoid(lp['absorption_percent']/100,lp['wavelength_nm']),np.trapezoid(-np.expm1(-2*tau),w))
 bp=LineDiagnostics(Fake(line,density_lo,0,L,T,u)).profile(ident);bp2=LineDiagnostics(Fake(line,2*density_lo,0,L,T,u)).profile(ident)
 testsave('fixed',ident,'lower level x2: max tau without stimulated term',bp2['tau'].max(),2*bp['tau'].max())
 widths=2*np.sqrt(2*np.log(2))*wave0/SC*np.sqrt(KK*T/mass)
 testsave('fixed',ident,'Gaussian Doppler FWHM diagnostic',P['doppler_FWHM_max_nm'],widths,1e-8)
 uu=2e6
 sh=LineDiagnostics(Fake(line,density_lo,density_hi,L,T,uu)).profile(ident)
 center=wave0/(1+uu/SC); got=sh['wavelength_nm'][np.argmax(sh['tau'])]
 testsave('fixed',ident,'positive +20 km/s drift: blue center',got,center,1e-9)
 # Measure actual emergent diagnostic lines in frequency; compare the independent Voigt FWHM.
 znu=(SC*1e7/w-nu0)[::-1]
 vv=(J*w*w/(SC*1e7))[::-1]; hh=0.5*vv.max(); ii=int(np.argmax(vv))
 l=int(np.where(vv[:ii]<hh)[0][-1]); rr=int(np.where(vv[ii:]<hh)[0][0]+ii)
 left=np.interp(hh,vv[l:l+2],znu[l:l+2]);right=np.interp(hh,vv[rr-1:rr+1][::-1],znu[rr-1:rr+1][::-1])
 sg=nu0/SC*np.sqrt(KK*T/mass)
 # Compute radiative decay sums from native source bank, independently of profile object.
 rad=kin.meta['reaction_bank']; gma=sum(x['kinetics']['A_s'] for x in rad if x['kind'] in ('spontaneous','two_photon') and (line['upper'] in x['reactants'] or line['lower'] in x['reactants']))/(4*np.pi)
 fwhm=2*brentq(lambda z:voigt_profile(z,sg,gma)-0.5*voigt_profile(0,sg,gma),0,100*max(sg,gma))
 testsave('fixed',ident,'measured frequency FWHM vs independent natural+Doppler Voigt',right-left,fwhm,rtol=4e-4)
 # Independently integrate native fixed-temperature weak probe cross section and transmission law.
 st=f.states; idx={s['id']:i for i,s in enumerate(st)}
 mock=SimpleNamespace(cfg={'probe':dict(mode='flat',minimum_nm=wave0-.6,maximum_nm=wave0+.6,points=1001,path_cm=L,mu=.8)},Tn=T,length=L,cells=1,states=st,index=idx,data=SimpleNamespace(lines=[r]))
 probe=Probe(mock);pt,trans,_=probe.evaluate(f['n_cm3'][0]);rest=SC*1e8/probe.wavelength
 sigma=nu0/SC*np.sqrt(KK*T/mass)
 expected_tau=(g*density_lo-density_hi)*L/.8*A*(SC/nu0)**2/(8*np.pi)*voigt_profile(rest-nu0,sigma,A/(4*np.pi))
 testsave('fixed',ident,'weak-probe Voigt tau independent reference max absolute residual',max(abs(pt-expected_tau)),0.,atol=2e-8)
 testsave('fixed',ident,'Beer–Lambert transmission max absolute residual',max(abs(trans-np.exp(-expected_tau))),0.,atol=2e-8)
 center_tau=float(np.interp(wave0,w,tau))
 summary.append(dict(family=name,line_id=ident,wavelength_nm=wave0,tau_center=center_tau,depth_center_percent=100*-np.expm1(-center_tau),equivalent_width_nm=ew,thin_radiance_W_cm2_sr=I,gaussian_fwhm_nm=widths,velocity_shift_nm=got-wave0))
 profiles.append((name,ident,w,J,tau,D))
save('fixed_spectral_metrics.csv',summary)
save('fixed_profiles.csv',[dict(family=n,line_id=s,wavelength_nm=x,emission_W_cm2_sr_nm=j,tau=t,depth_fraction=a) for n,s,w,J,T,D in profiles for x,j,t,a in zip(w,J,T,D)])
fig,ax=plt.subplots(2,1,figsize=(8,7),layout='constrained')
for n,s,w,J,t,d in profiles:
 center=float(led.by_id[s]['wavelength_nm']); x=(w/center-1)*c/1000; mask=abs(x)<45
 ax[0].plot(x[mask],(J/np.max(J))[mask],label=n);ax[1].plot(x[mask],d[mask],label=n)
ax[0].set_ylabel('Normalized line radiance');ax[1].set(xlabel='Relative wavelength velocity (km/s)',ylabel='Absorption fraction')
handles,labels=ax[0].get_legend_handles_labels();skip=dict(zip(labels,handles));ax[0].legend(skip.values(),skip.keys(),fontsize=9)
fig.savefig(out/'fixed_line_profiles.png',dpi=180);plt.close(fig)
# Independent physical metrics on saved CLI populations, with exact spontaneous cascade as a separate oracle.
ns=len(kin.states); matrix=np.zeros((ns,ns)); indices={s['id']:i for i,s in enumerate(kin.states)}
for rr in kin.reactions:
 if rr['kind']!='spontaneous':continue
 i=next(indices[a] for a in rr['reactants'] if a in indices); j=next(indices[a] for a in rr['products'] if a in indices)
 A=rr['kinetics']['A_s'];matrix[i,i]-=A;matrix[j,i]+=A
n=kin['n_cm3']; times=kin['time_s']; oracle=np.array([expm(matrix*t)@n[0,0] for t in times])
testsave('kinetic','all states','CLI vs independent matrix-exponential linear cascade max residual / initial density',np.max(abs(oracle-n[:,0]))/n[0].sum(),0,atol=2e-5)
kinmetrics=[]
for name,r in native:
 ident='A:'+r['id']; line=led.by_id[ident]; i=indices[line['upper']]; pred=oracle[:,i]*float(r['A_s'])*h*line['nu_Hz']/(4*np.pi)*led.dx
 for t,tt in enumerate(times):
  p=led.profile(ident,time_index=t); w=p['wavelength_nm']; it=np.trapezoid(p['emission_W_cm2_sr_nm'],w)
  exact=n[t,0,i]*float(r['A_s'])*h*line['nu_Hz']/(4*np.pi)*led.dx
  testsave('kinetic',ident,'saved-profile integral vs saved population t='+str(tt),it,exact,rtol=1e-7)
  testsave('kinetic',ident,'saved radiance vs matrix exponential t='+str(tt),it,pred[t],rtol=3e-4,atol=1e-18)
  kinmetrics.append(dict(family=name,line_id=ident,t_s=tt,upper_density_cm3=n[t,0,i],lower_density_cm3=n[t,0,indices[line['lower']]],radiance_W_cm2_sr=it,center_depth_percent=100*-np.expm1(-np.interp(line['wavelength_nm'],w,p['tau'])),equivalent_width_nm=np.trapezoid(p['absorption_percent']/100,w)))
save('kinetic_spectral_metrics.csv',kinmetrics)
# Production saved weak probe over the entire run, not the mock above.
vp=kin['probe_wavelength_nm'];tp=kin['probe_tau'];tr=kin['probe_transmission']
testsave('kinetic','all probe points','CLI NPZ passive Beer–Lambert residual',np.max(abs(tr-np.exp(-tp))),0.,atol=2e-15)
fig,ax=plt.subplots(1,2,figsize=(10,4.2),layout='constrained')
for fam in dict.fromkeys(r['family'] for r in kinmetrics):
 ids=list(dict.fromkeys(r['line_id'] for r in kinmetrics if r['family']==fam))
 y=np.array([[r['radiance_W_cm2_sr'] for r in kinmetrics if r['line_id']==i] for i in ids]).sum(axis=0)
 ax[0].plot(times*1e9,y,label=fam);sel=[r for r in kinmetrics if r['line_id']==ids[-1]]
 ax[1].plot(times*1e9,[r['equivalent_width_nm'] for r in sel],label=fam)
ax[0].set(xlabel='Time (ns)',ylabel='Radiance (W cm⁻² sr⁻¹)',title='LS-branch sum by feature');ax[1].set(xlabel='Time (ns)',ylabel='Equivalent width (nm)',title='Strongest-A branch per feature');ax[0].legend(fontsize=8);fig.savefig(out/'kinetic_spectral_observables.png',dpi=180);plt.close(fig)
# Independently rank the original operator's metric; all native candidate lines available.
metrics={}
for kind in ['intensity','absorption']:
 rank=[]
 for l in led.lines:
  i=indices[l['lower']];j=indices[l['upper']];nu=l['nu_Hz'];A=l['A_s']
  if kind=='intensity': a=n[:,:,j].sum(axis=1)*led.dx*A*h*nu/(4*np.pi)*l['spontaneous_enabled']
  else:
   g=float(led.states[l['upper']]['g'])/float(led.states[l['lower']]['g'])
   a=(g*n[:,:,i]-n[:,:,j]).sum(axis=1)*led.dx*A*(SC/nu)**2/(8*np.pi)*SC/nu**2*1e7*l['absorption_available']
  s=float(np.max(a))
  if s>0:rank.append((s,l['id']))
 rank=sorted(rank,key=lambda q:(-q[0],q[1]))[:10]
 got=led.ranked(kind,count=10)
 testsave('kinetic','all lines',kind+' native top-10 matching independent radiance/thin EW ranking',sum(a[1]==b for a,b in zip(rank,got)),len(rank))
 for j,(value,ident) in enumerate(rank,1):metrics[(kind,j)]=dict(metric=kind,rank=j,line_id=ident,wavelength_nm=led.by_id[ident]['wavelength_nm'],score=value)
save('ranking_metrics.csv',list(metrics.values()))
# Counterexample: strongest line by modeled central depth is not the top positive thin-EW line.
ha=led.by_id['A:A:H_0:L006:H_0:L003'];he=led.by_id['A:A:He_0:L009:He_0:L004']
fa=Fake(ha,2e10,0.,2.,6500.,0.);fb=Fake(he,1.5e10,0.,2.,6500.,0.)
fa.d['n_cm3']+=fb.d['n_cm3']
fa.d['heavy_cm3']+=fb.d['heavy_cm3']
ra=LineDiagnostics(fa)
contrast=[]
for l in (ha,he):
 pp=ra.profile(l['id']);dep=float(-np.expm1(-np.interp(l['wavelength_nm'],pp['wavelength_nm'],pp['tau'])))
 contrast.append(dict(line_id=l['id'],wavelength_nm=l['wavelength_nm'],peak_depth_percent=dep*100,thin_EW_nm=ra.series(l,'absorption')[0]))
save('ranking_metric_counterexample.csv',contrast)
testsave('fixed','Halpha and He587.6','counterexample: center-depth and thin-EW choose opposite order',int(contrast[0]['peak_depth_percent']<contrast[1]['peak_depth_percent'] and contrast[0]['thin_EW_nm']>contrast[1]['thin_EW_nm']),1.)

note('scope','all','native rank by center depth', 'NOT IMPLEMENTED')
note('scope','all','optically thick emergent line radiance in passive line diagnostic (thin only)', 'NOT IMPLEMENTED')
note('scope','all','resolved non-Maxwellian spectral profiles in passive line diagnostic (moment Voigt only)', 'NOT IMPLEMENTED')
save('stage8_checks.csv',checks)
print({s:sum(r['status']==s for r in checks) for s in sorted({r['status'] for r in checks})})
for r in checks:
 if r['status']=='FAIL':print(r)
