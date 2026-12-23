"""Independent stage-5 operator tests, not a physical validation of elastic rate data."""
from pathlib import Path
import argparse, csv, sys, json, os, traceback
import numpy as np
from scipy.optimize import least_squares
from scipy.special import logsumexp
D=Path(__file__).resolve().parent
P=argparse.ArgumentParser()
P.add_argument('--source',type=Path,default=D.parents[1]/'validation_source'/'exact')
a=P.parse_args()
os.environ.setdefault('NUMBA_CACHE_DIR',str(D/'numba_cache'))
os.environ.setdefault('MPLCONFIGDIR',str(D/'mpl_cache'))
sys.dont_write_bytecode=True
sys.path[:0]=[str(a.source/'src'),str(a.source/'tests')]
from particle_kinetics import PhaseGrid, ME, EV
cfg=json.loads((D/'settings.json').read_text())
grid=PhaseGrid(cfg['phase_grid'])
n=cfg['density_cm3']; log=cfg['coulomb_log']; times=np.array(cfg['normalized_times'])
# All moments for the benchmark are evaluated outside PhaseGrid.moments().
def moments(f,g):
    N=f.sum(); E=(f*g.e[:,None]).sum(); p=(f*g.vz).sum()*g.mass
    return np.array([N,E,p])
def errors(initial,final,g):
    ref=moments(initial,g); err=abs(moments(final,g)-ref)
    ref[2]=max(abs(ref[2]),np.sqrt(2*g.mass*EV*ref[0]*ref[1])*1e-8)
    return err/ref
def exact_target(f,g):
    N,E,p=moments(f,g); scale=E/N; vs=np.sqrt(2*scale*EV/g.mass)
    z=np.vstack((np.broadcast_to(g.e[:,None]/scale,g.shape).ravel(),g.vz.ravel()/vs))
    b=np.log((np.sqrt(g.e)[:,None]*g.we[:,None]*g.wmu).ravel())
    tgt=np.array([1.,p/(g.mass*N*vs)])
    def prob(x):
        l=b+x@z
        return np.exp(l-logsumexp(l))
    x=least_squares(lambda x:z@prob(x)-tgt,[-1.5,0.],xtol=1e-14,ftol=1e-14,gtol=1e-14)
    assert np.max(abs(z@prob(x.x)-tgt))<1e-10
    return (N*prob(x.x)).reshape(g.shape)
def thermal_benchmark(f,g):
    N,E,p=moments(f,g)
    return 2/3*(E/N-(p/N)**2/(2*g.mass*EV))
def shape(f,g,T,drift):
    return g.base*np.exp(-g.e[:,None]/T+g.mass*drift*g.vz/(EV*T))
fp=shape(None,grid,2.0,1.3e7);fp*=n/fp.sum()
f=np.full(grid.shape,0.);f[np.argmin(abs(grid.e-7.)),0]=.36*n;f[np.argmin(abs(grid.e-13.)),-1]=.61*n;f[np.argmin(abs(grid.e-1.)),2]=.03*n
outrows=[]; summary={}
for name,initial in [('ee_drifting_fixed_point',fp),('ee_counterstream',f)]:
    target=exact_target(initial,grid); T=thermal_benchmark(initial,grid)
    rate=2.91e-6*n*log/T**1.5
    cur=initial.copy(); prev=0
    dist0=np.sum(abs(initial-target))/n
    local=[]
    for tau in times:
        one,r=grid.ee_bgk(initial,tau/rate,log)
        cur,r2=grid.ee_bgk(cur,(tau-prev)/rate,log);prev=tau
        expected=target+(initial-target)*np.exp(-tau)
        dN,dE,dp=errors(initial,cur,grid)
        row=dict(case=name,nu_t=tau,time_s=tau/rate,independent_relaxation_rate_s1=rate,model_relaxation_rate_s1=r,temperature_eV=T,number_rel=dN,energy_rel=dE,momentum_rel=dp,target_l1=np.sum(abs(cur-target))/n,expected_target_l1=dist0*np.exp(-tau),analytic_l1=np.sum(abs(cur-expected))/n,single_vs_composed_l1=np.sum(abs(one-cur))/n,min_node=cur.min())
        outrows.append(row);local.append(row)
    summary[name]=dict(status='PASS' if all(max(q['number_rel'],q['energy_rel'],q['momentum_rel'])<1e-6 and q['analytic_l1']<1e-8 and q['min_node']>=0 and abs(q['model_relaxation_rate_s1']/rate-1)<1e-9 for q in local) else 'FAIL',tau_s=1/rate,initial_target_l1=dist0)
with (D/'ee_results.csv').open('w',newline='') as h:
    writer=csv.DictWriter(h,fieldnames=outrows[0]);writer.writeheader();writer.writerows(outrows)
try:
    import tests_mixture
    tests_mixture.ROOT=D
    from tests_mixture import build,config
    binary=[]
    for switch,label,heavy,requested_dt in [('ii_bgk','ii','H1',None),('ei_binary','ei','H1',1e-8),('ei_binary','ei','H1',1e-7),('ei_binary','ei','H1',1e-6),('ei_binary','ei','H1',1e-5),('neutral_elastic','e_neutral','H0',1e-6),('neutral_elastic','e_neutral_native_H','H0',1e-6),('neutral_elastic','e_neutral_native_H','H0',1e-4),('','neutral_neutral','H0',1e-6)]:
        try:
            q=config(); q['collisions'].update(relative_azimuth_points=4,scattering_azimuth_points=4)
            if switch:q['collisions'][switch]=True
            m=build(q); j=next(i for i,s in enumerate(m.states) if s['id']==heavy)
            m.P[:]=0; m.F[:]=0
            g=m.gh['H']; ge=m.ge
            h=shape(None,g,.1,1e5)+.2*shape(None,g,.07,-1e5);h*=1e7/h.sum()
            el=shape(None,ge,1.,2e7);el*=1e7/el.sum()
            if label=='ii':
                h[:]=0;h[3,0]=2e6;h[9,-1]=8e6;el[:]=0
            if label=='neutral_neutral':el[:]=0.
            m.P[0,j]=h;m.F[0]=el
            if label=='e_neutral':m.data.elastic[heavy]=(np.array([[1e-12,2e-15],[1000,2e-15]]),'synthetic constant',None)
            if label=='e_neutral_native_H':
                with (a.source/'data'/'elements'/'H'/'H_0_n9'/'electron_cross_sections.csv').open(encoding='utf-8-sig') as file:
                    native=[(float(v['energy_eV']),float(v['sigma_cm2'])) for v in csv.DictReader(file,delimiter=';') if v['kind']=='electron_elastic' and v['initial']==v['final']=='H_0:L001']
                assert len(native)>10
                m.data.elastic[heavy]=(np.array(sorted(native)),'packaged H ground-state electron elastic cross section',None)
            if label=='ii':
                rate=4.80e-8/np.sqrt(g.mass/1.67262192595e-24)*h.sum()*10/thermal_benchmark(h,g)**1.5
                dt=1/rate; tar=exact_target(h,g);expected=tar+(h-tar)/np.e
            else:dt=requested_dt
            m._binary(0,dt)
            h1=m.P[0,j];el1=m.F[0]
            m0=moments(h,g)+moments(el,ge);m1=moments(h1,g)+moments(el1,ge)
            dn,de,dp=abs(m1-m0)/abs(m0)
            hchange=np.sum(abs(h1-h))/h.sum()
            echange=np.sum(abs(el1-el))/el.sum() if el.sum() else 0
            st=('NOT_IMPLEMENTED' if label=='neutral_neutral' and hchange==0 else 'PASS' if max(dn,de,dp)<1e-6 else 'FAIL_CONSERVATION')
            exact_l1=float(np.sum(abs(h1-expected))/h.sum()) if label=='ii' else None
            if label=='ii' and exact_l1>1e-8:st='FAIL_BENCHMARK'
            if min(el1.min(),h1.min())<0:st='FAIL_POSITIVITY'
            binary.append(dict(case=label,status=st,dt_s=dt,total_number_error=dn,total_energy_error=de,total_pz_error=dp,heavy_l1=hchange,electron_l1=echange,independent_l1=exact_l1,electron_number_rel=abs(el1.sum()-el.sum())/max(el.sum(),1),heavy_number_rel=abs(h1.sum()-h.sum())/h.sum(),initial_E_eV_cm3=m0[1],initial_pz_g_cm2_s=m0[2]))
        except Exception as e:
            binary.append(dict(case=label,status='ERROR',dt_s=requested_dt,detail=str(e)));traceback.print_exc()
    with (D/'binary_results.csv').open('w',newline='') as h:
        keys=list(dict.fromkeys(k for row in binary for k in row))
        w=csv.DictWriter(h,fieldnames=keys);w.writeheader();w.writerows(binary)
    summary['binary']=binary
except Exception as e:
    summary['binary_fixture_error']=str(e);traceback.print_exc()
(D/'summary.json').write_text(json.dumps(summary,indent=2))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=[x for x in outrows if x['case']=='ee_counterstream']
fig,ax=plt.subplots()
ax.semilogy(times,[r['target_l1'] for r in rows],'o',label='Exact source')
ax.semilogy(times,[r['expected_target_l1'] for r in rows],'-',label='Independent exp(−νt)')
ax.set(xlabel='νt',ylabel='L¹ distance from discrete drifting equilibrium / n')
ax.legend();fig.tight_layout();fig.savefig(D/'ee_relaxation.png',dpi=180)
print(json.dumps(summary,indent=2))
