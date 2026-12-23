from pathlib import Path
import numpy as np
import sys
n=np.load(Path(sys.argv[1])/'mixture_history.npz'); E=n['heavy_energy_eV']; mu=n['heavy_mu']; P=n['heavy_phase_cm3']; F=n['electrons_cm3']; i=np.where(n['state_ids']=='H_0:L001')[0][0]; P=P[:,:,i];dz=.1; mass=1.008*1.66053906892e-24;ev=1.602176634e-12
v=np.sqrt(2*ev*E[:,None]/mass)*mu
P0=P[0].mean(axis=0); N0=P0.sum(); K0=(P0*E[:,None]).sum()*ev;M0=(P0*v).sum()*mass
assert np.max(np.abs(P[0]-P0))<1e-10
R=[]
for t,p in zip(n['time_s'],P):
 ref=P0*np.maximum(0,1-t*abs(v));actual=p.sum(axis=0)*dz
 R.append([t,actual.sum(),ref.sum(),N0-ref.sum(),(actual*E[:,None]).sum()*ev,(ref*E[:,None]).sum()*ev,(actual*v).sum()*mass,(ref*v).sum()*mass,(actual.sum()+N0-ref.sum()-N0)/N0])
np.savetxt(Path(__file__).parent/'native_H_independent.csv',R,delimiter=',',header='t_s,in_box_cm2,in_box_characteristics_cm2,out_characteristics_cm2,KE_box_erg_cm2,KE_box_ref_erg_cm2,Pz_box,Pz_box_ref,external_reference_balance_fraction',comments='')
print('initial N,M,K,pz',N0,N0*mass,K0,M0,'max negative',min(P.min(),F.min()),'max fraction difference',max(abs(r[-1]) for r in R),'max kinetic difference',max(abs(r[4]-r[5])/K0 for r in R),'max unintended states',float(n['populations_cm3'][:,:,np.arange(n['populations_cm3'].shape[2])!=i].max()))
