"""Evaluate report criteria on local CSVs. No previous results are inputs."""
import csv
import json
import math
from pathlib import Path


def measure(directory, completed):
    rows = []
    def read(name):
        with (directory/name).open(encoding='utf-8-sig',newline='') as f:
            return list(csv.DictReader(f))

    def test(name, jobs, tolerance, evaluate):
        value = ''
        status = 'PENDING'
        note = ''
        if all(j in completed for j in jobs.split()):
            try:
                value = float(evaluate())
                if not math.isfinite(value) or value<0:
                    raise ValueError('Некорректная метрика')
                status = 'PASS' if value <= tolerance else 'FAIL'
            except (OSError,ValueError,TypeError,KeyError,IndexError,ZeroDivisionError) as exc:
                status,note = 'ERROR',str(exc)
        rows.append(dict(test=name,status=status,error=value,limit=tolerance,steps=jobs,note=note))

    def peak(values,n=None):
        data = [abs(float(x)) for x in values]
        if not data or (n is not None and len(data)!=n) or not all(map(math.isfinite,data)):
            raise ValueError('Неполная или неконечная серия')
        return max(data)

    def cli(*names):
        import numpy as np
        for name in names:
            with np.load(directory/'transport'/name/'данные_для_графиков.npz',allow_pickle=False) as data:
                q = json.loads(str(data['metadata_json']))['quality']
                for key in ('charge','energy','mass','kinetic'):
                    if q[key+'_status']!='passed':return 1
                e = data['electrons_cm3'].sum(axis=(1,2,3))
                h = data['heavy_cm3'].sum(axis=(1,2,3,4))
                if not np.isfinite(e+h).all() or len(e)<2:return 1
                if name=='e_only':
                    if not (e[0]>e[-1]>=0 and max(h)==0):return 1
                else:
                    if e[0]+h[0]!=0 or max(e if name=='source_e' else h)<=0:return 1
        return 0

    def threshold():
        data=read('atomic/electron_impact_grid_convergence.csv')
        he=[r for r in data if r['species']=='He' and r['energy_grid'] in ('80','160')]
        true=[r for r in he if float(r['beam_energy_eV'])==40.]
        if len(true)!=2 or not all(float(r['rate_model_cm3_s'])>0 for r in true):
            raise ValueError('Нет надпорогового контроля')
        return peak((r[k] for r in he if float(r['beam_energy_eV'])==23.5
                     for k in ('rate_model_cm3_s','events_cm3','above_threshold_fraction')),6)

    def pulse():
        data=[r for r in read('transport/proton/pulse_history.csv') if r['case']=='p_0.5_mono']
        dose=max(float(r['injected_ref']) for r in data)
        return peak(((float(r['remaining'])-float(r['remaining_ref']))/dose for r in data),51)

    def basis():
        data=read('atomic/H_excitation_11.5_1e+10_basis_history_comparison.csv')
        ref=float(data[-1]['all_events_cm3'])
        if ref<=0 or float(data[-1]['auto_events_cm3'])<=0:return 1.
        return peak(float(r['peak_event_count_diff_cm3'])/ref for r in data)

    test('Фронт Vacuum', 'stream', .01,lambda:peak(
        (float(r['column'])-float(r['exact']))/1000 for r in read('transport/transport.csv')
        if r['periodic']=='False' and r['pulse']=='False'))
    test('Тепловой слой 16×4, доля от начального столбца', 'thermal', .01,lambda:peak((
        float(r['retained'])-float(r['continuum_ref']) for r in read('transport/thermal.csv')
        if r['distribution']=='isotropic Maxwell' and r['ne']=='16' and r['nmu']=='4'),6))
    test('Только электроны, CLI','e_only',0,lambda:cli('e_only'))
    test('Источники e и p без фона, CLI','source_e source_p',0,lambda:cli('source_e','source_p'))
    test('Столбец p 0,5 эВ, 10 ячеек','protons',.01,pulse)
    test('He 23,5 эВ, точный нуль','grid',0,threshold)
    test('Импульс при возбуждении и ионизации','impact_pz',1e-6,lambda:peak((
        float(r['total_pz_change_g_cm2_s'])/float(r['initial_electron_pz_g_cm2_s'])
        for r in read('atomic/electron_impact_directional_momentum.csv')),2))
    test('Фотоны H и He из шести кадров','rr',1e-8,lambda:peak((
        float(r['time_integrated_photons_trapezoid_cm3'])/float(r['event_density_cm3'])-1
        for r in read('atomic/radiative_recombination.csv')),2))
    test('Импульс e–i, 1/10/100 шагов','elastic_dt',1e-6,lambda:peak((
        r['momentum_signed_rel'] for r in read('elastic/ei_fixed_time_refinement.csv')),3))
    test('Полевой толчок, холодный пучок','kick',1e-6,lambda:peak((
        r[k] for r in read('fields/phase_kick_counterexample.csv')
        for k in ('relative_momentum_error','relative_energy_error','amount_residual')),12))
    test('Частота на 24 ячейках','frequency frequency_small',.01,lambda:peak((
        r['relative_fit_error'] for sub in ('fields','fields/compact_grid')
        for r in read(sub+'/plasma_frequency_fit.csv') if int(r['cells'])==24),3))
    test('Слабое возбуждение H, auto и all','grid',.01,basis)
    test('Профиль e без поля, 32 ячейки','ballistic',.01,lambda:peak((
        r['e_l1_rel_column'] for r in read('fields/neutral_slab_exact_ballistic_summary.csv')),6))
    return rows


def save_table(path,rows):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)
