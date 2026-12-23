"""Independent chemistry, conservation and missing-data tests for unmodified PlasmaTwin04."""
import argparse,csv,json,math,sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ap=argparse.ArgumentParser()
ap.add_argument('source',type=Path)
ap.add_argument('--part', choices=['all','penning','birth','recombination','missing'], default='all')
ns=ap.parse_args()
root=ns.source.resolve()
sys.path.insert(0,str(root/'src'))
from mixture_kinetics import MixtureSlab
from progress import Progress
O=Path(__file__).resolve().parent
ALL_R={v['id'] for f in (root/'data/reactions').glob('*/reactions.json') for v in json.loads(f.read_text(encoding='utf-8-sig'))['reactions']}
cfg0=json.loads((root/'configs/mixture_He_chemistry.json').read_text())
cfg0['atomic_data'].update(offline=True,element_directory='data/elements',prepared_directory='data/elements',cache_directory='cache/atomic_sources')
cfg0['chemistry'].update(directory='data/reactions',components_directory='data/components')
cfg0['level_selection']=dict(mode='all',missing_data='report')
cfg0['thickness_cm']=1.
cfg0['performance']['workers']=1
cfg0['phase_grid'].update(energy_points=32,angular_points=5)
cfg0['heavy_phase_grid'].update(energy_points=24,angular_points=5)
cfg0['radiation'].update(line_points=5,continuum_points=20)
cfg0['progress']={'mode':'quiet'}
EV=1.602176634e-12
def dump(name,seq):
    with (O/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in seq for k in row)))
        w.writeheader();w.writerows(seq)
def config(label,el,init,ne,te,temp,t,step,ids,policy='maxwellian_moments',atomic=False,eb=4):
    cfg=json.loads(json.dumps(cfg0));cfg['initial_cm3']=init
    cfg['atomic_data']['species']=el
    cfg['electron_initial']=dict(density_cm3=ne,Te_eV=te)
    cfg['heavy_initial']={s:{'Ti_K':temp} for s in ('H','He','H2','H2+','H3+','HeH+')}
    cfg['solver'].update(t_end_s=t,max_step_s=step,samples=11,min_step_s=1e-16)
    cfg['chemistry'].update(rate_policy=policy,disabled_ids=sorted(ALL_R-set(ids)))
    cfg['processes']['electron_ionization']=atomic
    cfg['phase_grid']['energy_max_eV']=eb
    (O/(label+'.json')).write_text(json.dumps(cfg,indent=2),encoding='utf-8')
    return cfg
def full(m,label,expected):
    m.solve()
    snaps=m.snapshots
    atoms={s['id']:s for s in m.states}
    hidx=[s['id'] for s in m.states]
    hcnt=np.array([[s.get('nuclei',{s['element']:1}).get(x,0) for x in ('H','He')] for s in m.states],dtype=float)
    q=np.array([s['charge'] for s in m.states])
    ch=[]
    for c in m.channels:
        terms={k:c['products'].get(k,0)-c['reactants'].get(k,0) for k in hidx+['e']}
        ch.append([terms[k] for k in hidx+['e']])
    ns0=np.r_[snaps[0]['n'][0],snaps[0]['F'].sum()]
    e0=moment(m,snaps[0]); n0=ns0[:-1]@hcnt
    top=np.maximum(np.max(np.abs([np.r_[s['n'][0],s['F'].sum()] for s in snaps]),axis=0),1e-90)
    res=[]; detail=[]
    for s in snaps:
        pops=np.r_[s['n'][0],s['F'].sum()]
        ne=pops[-1]; h=pops[:-1]; t=s['time_s']
        xi=np.asarray(s['integral'][0])@np.asarray(ch) if ch else np.zeros(len(ns0))
        rr=pops-ns0-xi
        e=moment(m,s)
        pref=np.einsum('j,j->',xi[:-1],-m.internal)
        denom=max(e0[2],abs(pref),e0[0]+e0[1],1e-99)
        trial=dict(case=label,t_s=t,nuclei_abs_cm2=float(np.linalg.norm(h@hcnt-n0,ord=np.inf)),nuclei_rel=float(np.max(abs(h@hcnt-n0)/np.maximum(n0,1.))),
            charge_abs_e_cm2=float(abs(h@q-ne-(ns0[:-1]@q-ns0[-1]))),charge_rel=float(abs(h@q-ne-(ns0[:-1]@q-ns0[-1]))/max(ne,ns0[-1],float(h@abs(q)),1.)),
            kinetic_heavy_eV_cm2=e[0],kinetic_electron_eV_cm2=e[1],absolute_energy_scale_eV_cm2=denom,relative_energy_error=(e[3]-e0[3])/denom,
            absolute_energy_error_eV_cm2=e[3]-e0[3],pz_g_cm_s_cm2=e[4],momentum_rel=(e[4]-e0[4])/max(e0[5],1.e-90),
            min_phase_cm3=min(s['F'].min(),s['P'].min()),max_population_residual_cm3=np.max(abs(rr)),max_scaled_per_state_residual=np.max(abs(rr)/top))
        ans=expected(t)
        for k,v in ans.items():
            idx=-1 if k=='e' else m.data.resolve(k)
            detail.append(dict(case=label,t_s=t,state=k,calculated_cm3=pops[idx],reference_cm3=v,absolute_difference_cm3=pops[idx]-v))
        for i,k in enumerate(hidx+['e']):
            if top[i]<=1e-90: continue
            trial['population_'+k]=pops[i]
        res.append(trial)
    dump(label+'_balances.csv',res)
    if detail:dump(label+'_reference.csv',detail)
    # This call records native quality checks, but figures above do not use them.
    native=m.export(O/('native_'+label))
    native_min={k:v for k,v in native.items() if k.endswith(('status','max_relative_residual','data_issues'))}
    err=max((abs(x['absolute_difference_cm3'])/max(max(abs(y['reference_cm3']) for y in detail if y['state']==x['state']),1e-90) for x in detail),default=0.)
    return dict(case=label,steps=m.steps,rejections=m.rejected,max_reference_rel=err,quality=json.dumps(native_min,ensure_ascii=False),coverage=' | '.join(sorted(m.data_issues)),**{k:max(abs(x[k]) for x in res) for k in ('nuclei_rel','charge_rel','relative_energy_error','max_scaled_per_state_residual','momentum_rel','max_population_residual_cm3','absolute_energy_error_eV_cm2')})
def moment(m,s):
    p=s['P'][0];f=s['F'][0];h=s['n'][0]
    groups=[m.gh[a['element']] for a in m.states]
    ek=float(sum(np.sum(x*g.e[:,None]) for x,g in zip(p,groups)))
    ee=float(np.sum(f*m.ge.e[:,None]));ei=float(h@m.internal)
    pz=float(sum(np.sum(x*g.vz)*g.mass for x,g in zip(p,groups))+np.sum(f*m.ge.vz)*m.ge.mass)
    scale=float(sum(np.sum(x*np.sqrt(g.vz*g.vz+g.vperp*g.vperp))*g.mass for x,g in zip(p,groups))+np.sum(f*np.sqrt(m.ge.vz*m.ge.vz+m.ge.vperp*m.ge.vperp))*m.ge.mass)
    return ek,ee,float(h@abs(m.internal)),ek+ee+ei,pz,scale
def ref_solution(ids,y0,deriv):
    sl=solve_ivp(deriv,(0,1),y0,rtol=3e-13,atol=1e-8,dense_output=True,method='DOP853')
    assert sl.success
    return lambda t: dict(zip(ids,sl.sol(t)))
def wrap(c,f):
    return lambda t: f(t/c)
results=list(csv.DictReader((O/'chemistry_summary.csv').open())) if ns.part!='all' and (O/'chemistry_summary.csv').exists() else []
def add(label,cfg,f,expectids=(),extra=None):
    results[:]=[row for row in results if row['case']!=label]
    try:
        m=MixtureSlab(cfg,root)
        actual={r['id'] for r in m.chemistry.reactions}
        if not set(expectids)<=actual: raise AssertionError((expectids,actual))
        out=full(m,label,f)
        print(label,{k:v for k,v in out.items() if k not in ('quality','coverage')},flush=True)
        if extra:out.update(extra(m))
        results.append(out)
    except Exception as e:
        print(label,repr(e),flush=True)
        import traceback
        traceback.print_exc()
        results.append(dict(case=label,error=repr(e)))
    dump('chemistry_summary.csv',results)
def birth_test():
    k=2.08e-9;ci=1e8;cn=1e9;t=0.1
    def model(u):
        a,b,_,_=u;rr=k*a*b;return -rr,-rr,rr,rr
    f=wrap(t,ref_solution(('H2+','H2','H3+','H'),[ci,cn,0,0],lambda _t,y:np.asarray(model(y))*t))
    for j,maxdt in enumerate((2e-3,1e-3,5e-4,2.5e-4)):
        name=f'H3_formation_dt{j}'
        c=config(name,['H'],{'H2+':ci,'H2':cn},0.,.025,300.,t,maxdt,['UMIST22:3196'])
        add(name,c,f,['UMIST22:3196'],lambda m:dict(k_by_initial_rate=float(m.snapshots[0]['events'][0,m.chemistry.reactions[0]['channel']]/(ci*cn)),q_model_eV=m.chemistry.reactions[0]['q']))
    name='H3_formation_cross_sections_only'
    c=config(name,['H'],{'H2+':ci,'H2':cn},0.,.025,300.,t,1e-2,['UMIST22:3196'],'cross_sections_only')
    add(name,c,lambda _t:{'H2+':ci,'H2':cn,'H3+':0.,'H':0.})
def recombination_test():
    t=1.e-6;ne=ci=1.e9
    for j in (0,1):
        ids=['UMIST22:1577','UMIST22:1578']; h2,h3=2.34e-8,4.36e-8
        k0=(h2+h3); name=f'H3_recombination_dt{j}'
        c=config(name,['H'],{'H3+':ci},ne,0.0258519998,300.,t,1.e-7/(4**j),ids)
        # Actual temperature approximately 300 K; no need to use solver's T as a benchmark.
        # Two exothermic branches: f1 k2/(k2+k3); n_i=n_e=n0/(1+n0*(k2+k3)t).
        def f(t):
            d=ne*(ne*k0*t)/(1+ne*k0*t)
            return {'H3+':ci-d,'e':ne-d,'H2':d*h2/k0,'H':d*(h2+3*h3)/k0}
        add(name,c,f,ids)
def penning_test():
    t=1.e-3;a=1e8;b=1e11;ks=5e-10
    ids=['RD82:He3S_H:PI','RD82:He3S_H:AI']
    name='penning_assoc'
    c=config(name,['H','He'],{'He_0:L002':a,'H':b},0.,0.03,650.,t,1e-5,ids,eb=40.)
    c['chemistry']['datasets']={'He3S_H':'RD1982'}
    # Actual source defaults select one dataset; inspect the document for its exact names.
    docs=json.loads((root/'data/reactions/H--He/reactions.json').read_text())
    for r in docs['reactions']:
        if r['id']==ids[0]:
            c['chemistry']['datasets']={r['alternative_group']:r['alternative']}
    (O/(name+'.json')).write_text(json.dumps(c,indent=2))
    def f(t):
        d=b-a;x=math.exp(-ks*d*t);aa=a*d*x/(b-a*x)
        return {'He_0:L002':aa,'H':b-(a-aa),'e':a-aa,'H+':(a-aa)*(1-90/650),'HeH+':(a-aa)*90/650}
    add(name,c,f,ids)
def missing_test():
    name='pure_H2_100eV'
    results[:]=[row for row in results if row['case']!=name]
    c=config(name,['H'],{'H2':1e13},1e3,.025,300.,2e-8,1e-9,['UMIST22:3196'],'cross_sections_only',atomic=True,eb=200.)
    # Replace phase grid directly in diagnostics; unlike physical kernel, only test inputs are adjusted.
    c['electron_initial']=dict(density_cm3=1.e3,Te_eV=1.)
    m=MixtureSlab(c,root)
    i=np.argmin(abs(m.ge.e-100));mu=np.argmax(m.ge.mu)
    m.initial_F[:]=0.;m.initial_F[0,i,mu]=1.e3
    c['validation_direct_phase_bin']=dict(actual_energy_eV=float(m.ge.e[i]),actual_mu=float(m.ge.mu[mu]))
    (O/(name+'.json')).write_text(json.dumps(c,indent=2))
    out=full(m,name,lambda t:{'e':1.e3,'H2':1.e13,'H2+':0.,'H3+':0.})
    out['molecular_channels_enabled']=';'.join(r['id'] for r in m.channels if 'H2' in r.get('reactants',{}) or 'H3+' in r.get('products',{}))
    out['test_energy_eV']=m.ge.e[i]
    out['h2plus_final_cm3']=m.n[0,m.data.resolve('H2+')]
    out['h3plus_final_cm3']=m.n[0,m.data.resolve('H3+')]
    results.append(out)
    dump('chemistry_summary.csv',results)
for name,fn in [('birth',birth_test),('recombination',recombination_test),('penning',penning_test),('missing',missing_test)]:
    if ns.part in (name,'all'):fn()
