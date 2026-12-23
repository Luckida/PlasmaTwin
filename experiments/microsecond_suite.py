"""Microsecond-level physical audit of real H/He kinetic data, reproducible locally.

Real atomic data, small periodic 1-D mesh, prescribed E=0. No simulation uses
synthetic collision cross sections. Injection fields n and |u| are physical
flux inputs; photon irradiation comes from the He 1083 nm spectrum.
"""
from __future__ import annotations
import argparse,csv,json,os,time,sys
from pathlib import Path
from copy import deepcopy
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
from mixture_kinetics import MixtureSlab, EV

END=1e-6
PUMP={
    'light':dict(id='light_1083nm',mode='radiation',enabled=True,position_cm=0.,width_cm=0.,
        normalization='integral',spectrum_mode='probe',multiplier_W_cm2=10.,direction='right',mu=1.),
    'ions':dict(id='Hplus',mode='ions',enabled=True,species='H+',position_cm=0.0025,
        width_cm=0.,density_cm3=5e8,velocity_cm_s=2e5,distribution=dict(Ti_K=650.)),
    'electrons':dict(id='electrons',mode='electrons',enabled=True,position_cm=.0075,
        width_cm=0.,density_cm3=1e7,velocity_cm_s=-1e7,distribution=dict(Te_eV=.2)),
}

def settings(name, te=.8, tgas=300, step=5e-8):
    c=json.loads((ROOT/'configs/pulsed_sources.json').read_text(encoding='utf-8'))
    c['cells']=2
    c['gas']['temperature_K']=float(tgas)
    c['electron_initial'].update(Te_eV=float(te),hot_fraction=0.,hot_Te_eV=float(te))
    c['phase_grid'].update(energy_points=32,angular_points=4)
    c['heavy_phase_grid'].update(energy_points=16,angular_points=4)
    c['radiation'].update(continuum_points=80,line_points=21)
    c['chemistry']['enabled']=False  # fast primary pulse matrix; chemistry checked separately
    c['level_selection'].update(mode='auto')
    c['processes']={'photo_bound_free':False,'radiative_recombination':False,'stimulated_recombination':False}
    c['performance']['workers']=1
    c['solver']=dict(t_end_s=END,max_step_s=step,min_step_s=1e-15,samples=11,max_steps=200000)
    c['spatial_sources']=[]
    c['diagnostics'].update(output_mode='compact',plots_on_finish=False,phase_history_csv=False)
    def add(mode,t0,t1):
        row=deepcopy(PUMP[mode]);row.update(start_s=t0,stop_s=t1)
        if mode=='ions':row['distribution']['Ti_K']=float(tgas)
        if mode=='electrons':row['distribution']['Te_eV']=max(.2,float(te))
        c['spatial_sources'].append(row)
    if name=='dark':pass
    elif name=='light_early':add('light',1e-7,4e-7)
    elif name=='light_late':add('light',6e-7,9e-7)
    elif name=='electron_early':add('electrons',1e-7,4e-7)
    elif name=='electron_late':add('electrons',6e-7,9e-7)
    elif name=='ion_early':add('ions',1e-7,4e-7)
    elif name=='ion_late':add('ions',6e-7,9e-7)
    elif name=='staggered':
        add('light',1e-7,3e-7);add('electrons',3e-7,5e-7);add('ions',6e-7,8e-7)
    elif name=='reversed':
        add('ions',1e-7,3e-7);add('electrons',4e-7,6e-7);add('light',7e-7,9e-7)
    elif name=='overlap':
        for mode in ('light','electrons','ions'):add(mode,2e-7,6e-7)
    else:raise ValueError(name)
    return c

CASES=[('dark',.5,300),('light_early',.5,300),('light_late',.5,300),
       ('electron_early',.5,300),('electron_late',2.,300),
       ('ion_early',.5,300),('ion_late',.5,300),
       ('staggered',.8,300),('reversed',2.,3000),('overlap',6.,10000),
       ('dark',2.,3000),('dark',6.,10000)]

def relmax(x,norm):return float(np.max(np.abs(x))/max(float(norm),1e-300))

def evaluate(model,name,te,tgas):
    m=model;sn=m.snapshots;final=sn[-1];S=m.network.matrix
    nuc=m.nuclear_counts.T@S[:m.ns]
    q=m.charges@S[:m.ns]-S[m.ns]
    n_in=m.initial_nuclei+m.sources.nuclei()
    atoms_scale=max(float(np.max(abs(n_in))),1.)
    all_charge=max(abs(m.initial_charge),abs(m.sources.charge()),float(m.initial_nuclei.sum()),1.)
    ene_scale=max(abs(m.initial_energy),abs(m.sources.energy_erg_cm2),abs(m.photon_work),abs(m.field_work),1e-300)
    comp_dev=[];el_dev=[];dose_dev=[]
    for snap in sn:
        s0=snap['n']-m.initial-snap['integral']@m.matrix.T-snap['transport']-snap['source_heavy']
        # Electronic population balance includes chemical electron yield.
        se=(snap['F'].sum(axis=(1,2))-m.initial_F.sum(axis=(1,2))
            -snap['integral']@m.electron_change-snap['electron_transport']-snap['source_electrons'])
        comp_dev.append(np.max(np.abs(s0))*m.dz)
        el_dev.append(np.max(np.abs(se))*m.dz)
        for k,item in enumerate(m.sources.items):
            expected=0. if item['mode']=='radiation' else item['rate_cm2_s']*max(0.,min(snap['time_s'],item['stop_s'])-item['start_s'])
            dose_dev.append(abs(snap['source_column'][k]-expected))
    nuc_bad=int(np.count_nonzero(np.abs(nuc)>0));charge_bad=int(np.count_nonzero(np.abs(q)>0))
    missing={s['id']:i for i,s in enumerate(m.states)}
    def pop(ident):
        return float(m.n[:,missing[ident]].sum()) if ident in missing else float('nan')
    row=dict(case=name,Te_eV=te,Tgas_K=tgas,duration_s=m.end,max_step_s=m.cfg['solver']['max_step_s'],
        steps=m.steps,rejections=m.rejected,states=m.ns,channels=m.nr,chemistry_reactions=len(m.chemistry.reactions),
        stoich_nuclei_bad=nuc_bad,stoich_charge_bad=charge_bad,
        max_nuclear_residual_rel=max(relmax(s['nuclei'],atoms_scale) for s in sn),
        max_charge_residual_rel=max(abs(float(s['charge']))/all_charge for s in sn),
        max_energy_residual_rel=max(abs(float(s['energy']))/ene_scale for s in sn),
        max_stoich_trajectory_residual_rel=max(comp_dev)/atoms_scale,
        max_electron_trajectory_residual_rel=max(el_dev)/atoms_scale,
        max_pulse_dose_abs_cm2=max(dose_dev or [0.]),
        minimum_phase_value=float(min(m.F.min(),m.P.min())),
        electron_column_change_cm2=float((m.F.sum()-m.initial_F.sum())*m.dz),
        source_column_cm2=float(sum(row['rate_cm2_s']*(row['stop_s']-row['start_s']) for row in m.sources.items if row['mode']!='radiation')),
        final_He2_3S_cm3=pop('He_0:L002')/m.cells,
        final_He2_3P_cm3=pop('He_0:L004')/m.cells,
        final_Hplus_cm3=pop('H_1:ground')/m.cells,
        notes_count=len(m.data_issues),basis_restarts=m.selection.restarts)
    return row

def run_case(name,te,tgas,step=5e-8):
    c=settings(name,te,tgas,step)
    m=MixtureSlab(c,ROOT/'configs');m.solve()
    metrics=evaluate(m,name,te,tgas)
    return m,metrics,c

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',default='microsecond_results');p.add_argument('--quick',action='store_true');p.add_argument('--convergence-only',action='store_true');args=p.parse_args()
    folder=Path(args.output).resolve();folder.mkdir(parents=True,exist_ok=True)
    allcases=[] if args.convergence_only else (CASES[:8] if args.quick else CASES)
    rows=[];histories=[];presets={}
    for j,(name,te,T) in enumerate(allcases,1):
        t=time.monotonic();m,result,cfg=run_case(name,te,T)
        label=f'{name}_Te{te:g}_T{T:g}'
        rows.append(dict(id=label,**result));presets[label]=cfg
        for snap in m.snapshots:
            histories.append(dict(id=label,time_s=snap['time_s'],n_He2_3P_cm3=float(snap['n'][:,next((k for k,x in enumerate(m.states) if x['id']=='He_0:L004'),0)].mean()),
                     electron_density_cm3=float(snap['F'].sum(axis=(1,2)).mean()),charge_residual_cm2=float(snap['charge']),
                     energy_residual_erg_cm2=float(snap['energy']),source_column_cm2=float(sum(snap['source_column']))))
        print(f'{j}/{len(allcases)} {label}: {time.monotonic()-t:.2f}s; max conservation (n,q,E)={result["max_nuclear_residual_rel"]:.2e}/{result["max_charge_residual_rel"]:.2e}/{result["max_energy_residual_rel"]:.2e}; steps={m.steps}, rej={m.rejected}',flush=True)
    # A/B step convergence at fixed physical parameters, compare FULL state, not only measured populations.
    convergence=[]
    for name,te,T in ([('staggered',.8,300),('overlap',6.,10000)] if args.convergence_only else []):
        ref=None
        for dt in [1e-7,5e-8,2.5e-8]:
            m,r,_=run_case(name,te,T,dt)
            if ref is None:reference=m.n.copy()
            convergence.append(dict(case=name,dt_s=dt,steps=m.steps,rejected=m.rejected,
                max_population_change_vs_coarsest=float(np.max(np.abs(m.n-reference))),
                final_He2_3P_cm3=r['final_He2_3P_cm3'],
                charge_residual_rel=r['max_charge_residual_rel'],energy_residual_rel=r['max_energy_residual_rel']))
            if dt==2.5e-8:ref=m.n.copy()
        for x in convergence:
            if x['case']==name:x['final_He2_3P_relative_error_vs_finest']=abs(x['final_He2_3P_cm3']-r['final_He2_3P_cm3'])/max(abs(r['final_He2_3P_cm3']),1.)
    for fname,data in [('cases.csv',rows),('history.csv',histories),('convergence.csv',convergence)]:
        if not data: continue
        with (folder/fname).open('w',newline='',encoding='utf-8') as f:
            out=csv.DictWriter(f,fieldnames=list(data[0]));out.writeheader();out.writerows(data)
    if presets:
        (folder/'configs.json').write_text(json.dumps(presets,ensure_ascii=False,indent=2),encoding='utf-8')
    from matplotlib import pyplot as plt
    if presets:
        plt.figure(figsize=(8,5))
    for label in [k for k in presets if k.startswith(('dark_Te0.5','light_early_Te0.5','light_late_Te0.5','staggered_'))]:
        x=[r for r in histories if r['id']==label]
        plt.plot([z['time_s']*1e6 for z in x],[z['n_He2_3P_cm3'] for z in x],label=label)
    if presets:
        plt.xlabel('Time, µs');plt.ylabel('He I 2³P population, cm⁻³ (average)');plt.legend(fontsize=8);plt.tight_layout();plt.savefig(folder/'pulsed_He_populations.png',dpi=180);plt.close()
    if convergence:
        plt.figure(figsize=(7,4))
    for name in (['staggered','overlap'] if convergence else []):
        c=[r for r in convergence if r['case']==name]
        plt.loglog([x['dt_s'] for x in c],[max(1e-16,x['final_He2_3P_relative_error_vs_finest']) for x in c],'o-',label=name)
    if convergence:
        plt.xlabel('max_step, s');plt.ylabel('relative difference vs finest dt');plt.legend();plt.tight_layout();plt.savefig(folder/'convergence.png',dpi=180);plt.close()
    if not rows:return 0
    summary=dict(case_count=len(rows),pass_stoich=all(not r['stoich_nuclei_bad'] and not r['stoich_charge_bad'] for r in rows),
         max_nuclear_rel=max(r['max_nuclear_residual_rel'] for r in rows),max_charge_rel=max(r['max_charge_residual_rel'] for r in rows),
         max_energy_rel=max(r['max_energy_residual_rel'] for r in rows),max_trajectory_stoich_rel=max(r['max_stoich_trajectory_residual_rel'] for r in rows),
         max_electron_stoich_rel=max(r['max_electron_trajectory_residual_rel'] for r in rows),
         max_pulse_dose_abs_cm2=max(r['max_pulse_dose_abs_cm2'] for r in rows),
         no_negative_states=all(r['minimum_phase_value']>=-1e-15 for r in rows))
    (folder/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    print('SUMMARY',summary,flush=True)
    return 0
if __name__=='__main__':sys.exit(main())
