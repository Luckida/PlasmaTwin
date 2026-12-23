"""Lossless t/x slices; scalar tables and multidimensional phase/spectral arrays.
The existing output grid is used (no interpolation and no solver changes).
"""
import csv
import json
from pathlib import Path
import shutil
import tempfile
import os
import re
import traceback
import numpy as np

ROOT_NAME = 'развертки'
TIME = 'по_времени'
SPACE = 'по_пространству'
MARKER = 'manifest.json'


def long_path(path):
    """Use extended absolute paths for Windows, including UNC shares."""
    p=Path(path)
    if os.name!='nt':return p
    name=os.path.abspath(p)
    prefix='\\\\?\\'
    if name.startswith(prefix):return Path(name)
    if name.startswith('\\\\'):return Path(prefix+'UNC\\'+name[2:])
    return Path(prefix+name)


def reaction_labels(reactions):
    """Formula first, retain a short channel number only for ambiguous formulas."""
    from collections import Counter
    counts=Counter(r['reaction'] for r in reactions)
    return [r['reaction']+(f" · {r['kind']} · R{i+1:06d}" if counts[r['reaction']]>1 else '') for i,r in enumerate(reactions)]


def reaction_folder(k, reaction):
    # Windows forbids < > : " / \ | ? *. Preserve the chemical equation,
    # including charge and spectroscopic notation, but sanitize path punctuation.
    formula=re.sub(r'[<>:"/\\|?*\x00-\x1f]', '_', reaction['reaction'])
    formula=re.sub(r'\s+', ' ', formula).strip(' .')
    # Leave room for deeply nested output paths, and preserve a unique suffix.
    return f'{formula[:100].rstrip(" .")} — {k+1:06d}'


def table(path, header, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        w = csv.writer(stream, delimiter=';')
        w.writerow(header)
        w.writerows(rows)


def _text(v):
    return '' if not np.isfinite(v) else float(v)


def write_slices(root, times, positions, columns, values, start=0):
    """values[time, cell, column]; start is an index on the original grid."""
    values = np.asarray(values)
    if values.shape != (len(times), len(positions), len(columns)):
        raise ValueError(f'Invalid slice shape: {root}: {values.shape}')
    for sub in (TIME, SPACE):
        (root/sub).mkdir(parents=True, exist_ok=True)
    for i in range(len(positions)):
        table(root/TIME/f'cell_{i+1:06d}.csv', ['time_index','time_s','cell','position_cm',*columns],
              ([a,float(times[a]),i+1,float(positions[i]),*map(_text,values[a,i])] for a in range(start,len(times))))
    for a in range(start,len(times)):
        table(root/SPACE/f't_{a:06d}.csv', ['time_index','time_s','cell','position_cm',*columns],
              ([a,float(times[a]),i+1,float(x),*map(_text,values[a,i])] for i,x in enumerate(positions)))


def save_npz(path, **arrays):
    # Use a binary handle instead of passing a Windows extended path to zipfile.
    with path.open('wb') as stream:np.savez_compressed(stream,**arrays)


def write_tensor(root, times, positions, values, axes):
    """Each NPZ is independently readable, with its coordinate axes."""
    values=np.asarray(values)
    if values.shape[:2] != (len(times),len(positions)):
        raise ValueError(f'Invalid tensor shape: {root}: {values.shape}')
    for sub in (TIME, SPACE):
        (root/sub).mkdir(parents=True, exist_ok=True)
    for i,x in enumerate(positions):
        save_npz(root/TIME/f'cell_{i+1:06d}.npz',time_s=times,position_cm=x,cell=i+1,values=values[:,i],**axes)
    for a,t in enumerate(times):
        save_npz(root/SPACE/f't_{a:06d}.npz',time_s=t,time_index=a,position_cm=positions,cell=np.arange(1,len(positions)+1),values=values[a],**axes)


def collect_top_membership(times, positions, events, targets, top_indices):
    """Union over actual local rankings, preserving target and direction.
    No zero-rate leaders; fractions use all channels of the same target.
    """
    records={}
    for a,t in enumerate(times):
        for z,x in enumerate(positions):
            for ident,label,direction,weights in targets:
                speeds=events[a,z]*weights
                selected=top_indices(speeds)
                if not selected:continue
                total=float(speeds.sum());coverage=float(speeds[selected].sum()/total)
                for rank,k in enumerate(selected,1):
                    records.setdefault(k,[]).append((a,float(t),z+1,float(x),ident,label,direction,rank,float(speeds[k]),float(speeds[k]/total),coverage))
    return records


def export_slices(model, folder, arrays, metadata, memberships=None):
    from line_diagnostics import kinetic_moments, ME, EV, AMU, LineDiagnostics
    m=model; times=arrays['time_s'];positions=arrays['position_cm'];states=metadata['states'];reactions=metadata['reactions']
    state_ids=[s['id'] for s in states];reaction_names=reaction_labels(reactions)
    folder=long_path(folder); destination=folder/ROOT_NAME
    if destination.exists() and not (destination/MARKER).is_file():
        raise FileExistsError(f'Не перезаписываю пользовательскую папку {destination}')
    fresh=not destination.exists()
    if fresh:
        destination.mkdir(parents=True,exist_ok=False);tmp=destination
    else:tmp=Path(tempfile.mkdtemp(prefix='.sx_',dir=folder))
    manifest={'schema':1,'run_id':metadata.get('run_id'),'time_grid':'saved_output_and_accepted' if m.cfg.get('solver',{}).get('save_accepted_steps',False) else 'saved_output','time_count':len(times),'cell_count':len(positions),'categories':[], 'errors':[], 'top_policy':'first entry in any local top-5; retain all later samples; ranks only when actually in top'}
    # Immediately publish a marker for a new run; a crash cannot leave a folder
    # that the next export mistakes for an unrelated user directory.
    if fresh:(tmp/MARKER).write_text(json.dumps(dict(manifest,status='writing'),ensure_ascii=False),encoding='utf-8')
    def record_error(name):
        manifest['errors'].append({'category':name,'traceback':traceback.format_exc()})
    def scalar(name, columns, values, start=0):
        try:
            m.progress.module(name,force=True)
            write_slices(tmp/name,times,positions,columns,values,start)
            manifest['categories'].append(dict(path=name,format='csv',columns=columns,start_index=int(start)))
        except Exception:
            record_error(name)
    def tensor(name,values,axes,dimensions,unit):
        try:
            m.progress.module(name,force=True)
            write_tensor(tmp/name,times,positions,values,axes)
            manifest['categories'].append(dict(path=name,format='npz',dimensions=['time','cell',*dimensions],unit=unit))
        except Exception:
            record_error(name)
    def temporal(name,values,axes=None,unit=''):
        try:
            m.progress.module(name,force=True)
            p=tmp/name/TIME;p.mkdir(parents=True,exist_ok=True)
            values=np.asarray(values)
            if values.ndim==1:table(p/'history.csv',['time_index','time_s',name],([i,float(t),_text(values[i])] for i,t in enumerate(times)))
            elif axes and len(axes)==1 and values.ndim==2:
                axis=next(iter(axes));table(p/'history.csv',['time_index','time_s',*[f'{axis}={v}' for v in axes[axis]]],([i,float(t),*map(_text,values[i])] for i,t in enumerate(times)))
            else:save_npz(p/'history.npz',time_s=times,values=values,**(axes or {}))
            manifest['categories'].append(dict(path=name,format='global_time',unit=unit))
        except Exception:
            record_error(name)
    try:
        table(tmp/'time_grid.csv',['time_index','time_s'],enumerate(times))
        table(tmp/'space_grid.csv',['cell','position_cm'],enumerate(positions,1))
        table(tmp/'states.csv',['id','label','mass_u'],((s['id'],s['display_label'],s['mass_u']) for s in states))
        table(tmp/'reactions.csv',['id','reaction','kind'],((r['id'],r['reaction'],r['kind']) for r in reactions))
        n=arrays['n_cm3'];f=arrays['electrons_cm3'];h=arrays['heavy_cm3'];ne=f.sum(axis=(-2,-1))
        scalar('концентрации_уровней',[s['display_label']+' [cm^-3]' for s in states]+['e⁻ [cm^-3]'],np.concatenate([n,ne[...,None]],axis=2))
        groups=metadata['components']; comps=list(groups)
        scalar('концентрации_компонентов',[s+' [cm^-3]' for s in comps]+['e [cm^-3]'],np.stack([n[:,:,groups[s]].sum(axis=2) for s in comps]+[ne],axis=2))
        scalar('скорости_реакций',[r+' [cm^-3 s^-1]' for r in reaction_names],arrays['reaction_rates'])
        scalar('интегралы_реакций',[r+' [cm^-3]' for r in reaction_names],arrays['reaction_integrals'])
        stoich=np.vstack([arrays['stoichiometry'],arrays['electron_stoichiometry']])
        try:
            top=tmp/'топ5_реакций';top.mkdir();index=[]
            if memberships is None:memberships=memberships_from_arrays(arrays,metadata)
            scope_weights={('Все реакции','события'):np.ones(len(reactions))}
            for ident,weights in [(s,stoich[j]) for j,s in enumerate(state_ids)]+[('компонент:'+s,stoich[groups[s]].sum(axis=0)) for s in comps]+[('e',stoich[-1])]:
                scope_weights[ident,'заселение']=np.maximum(weights,0)
                scope_weights[ident,'расселение']=np.maximum(-weights,0)
            totals={}
            for key in { (row[4],row[6]) for records in memberships.values() for row in records }:totals[key]=arrays['reaction_rates']@scope_weights[key]
            for k,records in sorted(memberships.items()):
                try:
                    start=min(row[0] for row in records);r=reactions[k];name=reaction_folder(k,r);p=top/name;p.mkdir(parents=True,exist_ok=True)
                    ranks=np.zeros((len(times),len(positions)));counts=np.zeros_like(ranks)
                    for a,_,cell,_,_,_,_,rank,*_ in records:
                        i=cell-1;counts[a,i]+=1;ranks[a,i]=min(ranks[a,i],rank) if ranks[a,i] else rank
                    rate=arrays['reaction_rates'][:,:,k];integral=arrays['reaction_integrals'][:,:,k]
                    # Keep full physical values after first entry, regardless of subsequent rank.
                    columns=['rate_cm3_s','integral_cm3','integral_since_entry_cm3','in_top5','best_rank','top_scope_count']
                    values=[rate,integral,integral-integral[start:start+1],(counts>0).astype(float),np.where(counts>0,ranks,np.nan),counts]
                    scope_ranks={}
                    for a,_,cell,_,ident,_,direction,rank,*_ in records:
                        key=(ident,direction)
                        if key not in scope_ranks:scope_ranks[key]=np.full_like(rate,np.nan)
                        scope_ranks[key][a,cell-1]=rank
                    for key,rank_history in sorted(scope_ranks.items()):
                        target_rate=rate*scope_weights[key][k];total=totals[key]
                        fraction=np.divide(target_rate,total,out=np.full_like(rate,np.nan),where=total>0)
                        prefix=' | '.join(key)
                        columns.extend([prefix+' | rate_cm3_s',prefix+' | fraction_of_all',prefix+' | rank'])
                        values.extend([target_rate,fraction,rank_history])
                    scalar('топ5_реакций/'+name,columns,np.stack(values,axis=2),start)
                    table(p/'ranking_membership.csv',['time_index','time_s','cell','position_cm','target_id','target','direction','rank','target_rate_cm3_s','fraction_of_all','top5_coverage'],records)
                    index.append([name,r['id'],r['reaction'],start,float(times[start])])
                except Exception:
                    record_error('топ5_реакций/'+reaction_names[k])
            table(top/'index.csv',['folder','reaction_id','reaction','first_time_index','first_time_s'],index)
        except Exception:
            record_error('топ5_реакций')
        scalar('заселение',[i+' [cm^-3 s^-1]' for i in state_ids+['e']],arrays['reaction_rates']@np.maximum(stoich,0).T)
        scalar('расселение',[i+' [cm^-3 s^-1]' for i in state_ids+['e']],arrays['reaction_rates']@np.maximum(-stoich,0).T)
        scalar('чистый_химический_источник',[i+' [cm^-3 s^-1]' for i in state_ids+['e']],arrays['reaction_rates']@stoich.T)
        scalar('плотность_заряда',['charge [e/cm^3]'],(n@np.array([s['charge'] for s in states])-ne)[...,None])
        if 'electric_field_V_cm' in m.snapshots[0]:scalar('электрическое_поле',['E_z [V/cm]'],np.asarray([s['electric_field_V_cm'] for s in m.snapshots])[...,None])
        scalar('невязки_кинетики',[s+' [cm^-3]' for s in state_ids]+['e [cm^-3]'],np.concatenate([arrays['kinetic_residual_cm3'],arrays['kinetic_residual_e_cm3'][...,None]],axis=2))
        for key,name,ids in [('transport','перенос_тяжёлых',state_ids),('source_heavy','источники_тяжёлых',state_ids),('electron_transport','перенос_электронов',['e']),('source_electrons','источники_электронов',['e'])]:
            if not all(key in s for s in m.snapshots):continue
            v=np.asarray([s[key] for s in m.snapshots]);scalar(name,[i+' [cm^-3]' for i in ids],v if v.ndim==3 else v[...,None])
        electron_axes=dict(energy_eV=arrays['energy_eV'],mu=m.ge.mu,energy_weights_eV=m.ge.we,angular_weights=m.ge.wmu)
        gh=next(iter(m.gh.values()));heavy_axes=dict(state_id=np.asarray(state_ids),energy_eV=gh.e,mu=gh.mu,energy_weights_eV=gh.we,angular_weights=gh.wmu)
        tensor('фазовые_распределения_электронов',f,electron_axes,['energy_eV','mu'],'cm^-3 per bin')
        tensor('фазовые_распределения_тяжёлых',h,heavy_axes,['state_id','energy_eV','mu'],'cm^-3 per bin')
        scalar('энергетические_распределения_электронов',[f'E={e:.17g} eV [cm^-3/eV]' for e in m.ge.e],f.sum(axis=-1)/m.ge.we)
        tensor('энергетические_распределения_тяжёлых',h.sum(axis=-1)/gh.we,dict(state_id=np.asarray(state_ids),energy_eV=gh.e,energy_weights_eV=gh.we),['state_id','energy_eV'],'cm^-3 eV^-1')
        moments=[];energies=[]
        for j,s in enumerate(states):
            mass=float(s['mass_u'])*AMU;vz=np.sqrt(2*gh.e[:,None]*EV/mass)*gh.mu[None,:]
            moments.append(kinetic_moments(h[:,:,j],gh.e,vz,mass));energies.append(np.sum(h[:,:,j]*gh.e[:,None],axis=(-2,-1)))
        moments.append(kinetic_moments(f,m.ge.e,m.ge.vz,ME));energies.append(np.sum(f*m.ge.e[:,None],axis=(-2,-1)))
        for key,name,unit in [('mean','температура_средняя','K'),('parallel','температура_продольная','K'),('perpendicular','температура_поперечная','K'),('velocity','средняя_скорость','cm/s')]:
            scalar(name,[s+f' [{unit}]' for s in state_ids+['e']],np.stack([np.where(v['density']>0,v[key],np.nan) for v in moments],axis=2))
        scalar('средняя_энергия',[s+' [eV]' for s in state_ids+['e']],np.stack([np.divide(e,v['density'],out=np.full_like(e,np.nan),where=v['density']>0) for e,v in zip(energies,moments)],axis=2))
        scalar('плотность_кинетической_энергии',[s+' [eV/cm^3]' for s in state_ids+['e']],np.stack(energies,axis=2))
        spectral=dict(frequency_Hz=arrays['photon_nu_Hz'])
        for key,name,unit in [('emission','излучение','erg cm^-3 s^-1 Hz^-1'),('opacity','коэффициент_поглощения','cm^-1'),('mean_4piJ','поле_излучения','erg cm^-2 s^-1 Hz^-1')]:
            if key in arrays:v=arrays[key]
            elif all(key in s['field'] for s in m.snapshots):v=np.asarray([s['field'][key] for s in m.snapshots])
            else:continue
            tensor(name,v,spectral,['frequency_Hz'],unit)
        for key in ('outgoing_left','outgoing_right'):temporal(key,arrays[key],spectral,'erg cm^-2 s^-1 Hz^-1')
        # Diagnostic lines use precisely the existing passive diagnostic formulae.
        class Data:
            meta=metadata
            def __getitem__(self,key):return arrays[key]
        d=Data();d.states=states;d.reactions=reactions
        lines=LineDiagnostics(d)
        if lines.lines:
            table(tmp/'lines.csv',['id','wavelength_nm','label'],((r['id'],r['wavelength_nm'],r['label']) for r in lines.lines))
            for kind,name,unit in [('emission','излучение_линий','W cm^-3 sr^-1'),('absorption','поглощение_линий','nm cm^-1')]:
                scalar(name,[r['id']+' ['+unit+']' for r in lines.lines],np.stack([lines.values(r,kind) for r in lines.lines],axis=2))
        if 'probe_tau_position' in arrays:
            axes=dict(wavelength_nm=arrays['probe_wavelength_nm']);tau=arrays['probe_tau_position']
            tensor('зонд_оптическая_толщина',tau,axes,['wavelength_nm'],'1')
            tensor('зонд_пропускание',np.exp(-tau),axes,['wavelength_nm'],'1')
            for key in ('probe_tau','probe_transmission'):temporal(key,arrays[key],axes,'1')
        scalar_bal=arrays['conservation_relative'];temporal('балансы',scalar_bal,{'quantity':['mass','charge','kinetic','energy']},'relative')
        # Other numeric diagnostics are global or surface quantities, not cell values.
        local_keys={'time_s','F','P','n','events','integral','transport','electron_transport','source_heavy','source_electrons','electric_field_V_cm','field'}
        for key in m.snapshots[0]:
            if key in local_keys:continue
            v=np.asarray([s[key] for s in m.snapshots]);
            if v.dtype.kind in 'biuf':temporal('общие/'+key,v)
        for key in sorted({key for snap in m.snapshots for key in snap['field']}):
            if key in ('emission','opacity','mean_4piJ','outgoing_left_flux','outgoing_right_flux','widths_cm'):continue
            sample=next(s['field'][key] for s in m.snapshots if key in s['field'])
            # The transfer solver omits this field when internal sources are off.
            missing=np.zeros_like(sample) if key=='internal_injected_flux' else np.full(np.shape(sample),np.nan)
            v=np.asarray([s['field'].get(key,missing) for s in m.snapshots]);
            if v.dtype.kind not in 'biuf':continue
            if key=='lambda_operator' and v.shape[:3]==(len(times),len(positions),len(positions)) and v.ndim==4:
                tensor('оператор_лямбда',v,dict(source_position_cm=positions,**spectral),['source_position_cm','frequency_Hz'],'transfer operator')
            else:temporal('радиационные_балансы/'+key,v,spectral if v.ndim==2 and v.shape[1]==len(arrays['photon_nu_Hz']) else None)
    except Exception:
        record_error('подготовка данных')
    try:
        (tmp/'README.txt').write_text('По времени: одна таблица/NPZ на ячейку, все сохранённые моменты. По пространству: один файл на момент, все ячейки. Индексы времени с 0, ячеек с 1. NPZ values содержит исходные числа, оси приложены. Пустая ячейка CSV означает неопределённую величину, не ноль. Глобальные и поверхностные величины имеют только временную историю. Топ-5: первое попадание в любой локальный рейтинг, далее все моменты и ячейки; best_rank пуст вне топа, детали в ranking_membership.csv. Для каждой цели, в которой реакция когда-либо была в топе, записаны её вклад и доля от всех процессов цели непрерывно с первого входа реакции; место пусто, когда реакция не в рейтинге данной цели. Интеграл с момента входа отсчитывается от интеграла на первом сохранённом моменте.\n',encoding='utf-8')
        if manifest['errors']:
            (tmp/'Ошибки_категорий.txt').write_text('\n\n'.join(e['category']+'\n'+e['traceback'] for e in manifest['errors']),encoding='utf-8')
        manifest['status']='partial' if manifest['errors'] else 'saved'
        manifest['generated_files']=[p.relative_to(tmp).as_posix() for p in tmp.rglob('*') if p.is_file()]
        (tmp/MARKER).write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
        if fresh:pass
        elif destination.exists():
            old=json.loads((destination/MARKER).read_text(encoding='utf-8'))
            generated=set(old.get('generated_files',[]))|{MARKER}
            # Keep files added by the user, including PNGs saved from the viewer.
            for path in destination.rglob('*'):
                if path.is_file() and path.relative_to(destination).as_posix() not in generated:
                    rel=path.relative_to(destination);target=tmp/rel
                    if target.exists():
                        target=tmp/'пользовательские_файлы'/rel
                        i=1
                        while target.exists():
                            target=target.with_name(f'{i}_{rel.name}');i+=1
                    target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,target)
            backup=Path(tempfile.mkdtemp(prefix='.slices_previous_',dir=folder));backup.rmdir()
            destination.rename(backup)
            try:tmp.rename(destination)
            except BaseException:
                backup.rename(destination);raise
            shutil.rmtree(backup)
        else:tmp.rename(destination)
    except Exception as exc:
        raise RuntimeError(f'Не удалось опубликовать развертки. Уже записанные файлы сохранены в {tmp}: {exc}') from exc
    return manifest


def memberships_from_arrays(arrays, metadata):
    from result_store import top_indices
    states=metadata['states'];stoich=arrays['stoichiometry'];events=arrays['reaction_rates']
    targets=[('Все реакции','Все реакции','события',np.ones(events.shape[-1]))]
    scopes=[(s['id'],s['display_label'],stoich[j]) for j,s in enumerate(states)]
    scopes += [('компонент:'+name,name,stoich[ids].sum(axis=0)) for name,ids in metadata['components'].items()]
    scopes += [('e','e⁻',arrays['electron_stoichiometry'])]
    for ident,label,weights in scopes:
        targets += [(ident,label,'заселение',np.maximum(weights,0)),(ident,label,'расселение',np.maximum(-weights,0))]
    return collect_top_membership(arrays['time_s'],arrays['position_cm'],events,targets,top_indices)


def restore_slices(folder):
    """Rebuild all available exports from a completed run, without solving."""
    from types import SimpleNamespace
    from scipy.special import eval_legendre, roots_jacobi
    from radiation import weights
    from result_store import ResultData
    from progress import Progress
    d=ResultData(folder,include_export_inputs=True);a=d.arrays;nt=len(a['time_s'])
    def angular_weights(mu):
        n=len(mu);return 1/(n*(n-1)*eval_legendre(n-1,mu)**2)
    ne=a['electrons_cm3'].shape[-1]
    mu=a.get('electron_mu',np.r_[-1.,roots_jacobi(ne-2,1.,1.)[0],1.])
    ge=SimpleNamespace(e=a['energy_eV'],we=a['energy_weights_eV'],mu=mu,wmu=angular_weights(mu),vz=a['electron_vz_cm_s'])
    hm=a['heavy_mu'];he=a['heavy_energy_eV'];gh=SimpleNamespace(e=he,mu=hm,we=a.get('heavy_energy_weights_eV',weights(he)),wmu=angular_weights(hm))
    snapshots=[{'field':{}} for _ in range(nt)]
    for key,v in a.items():
        if key.startswith('snapshot__'):
            name=key.removeprefix('snapshot__')
            for i,snap in enumerate(snapshots):snap[name]=v[i]
        if key.startswith('radiation__'):
            name=key.removeprefix('radiation__')
            for i,snap in enumerate(snapshots):snap['field'][name]=v[i]
    model=SimpleNamespace(cfg=d.meta.get('config',{}),ge=ge,gh={'all':gh},snapshots=snapshots,progress=Progress('off'))
    manifest=export_slices(model,folder,a,d.meta)
    missing=[key for key in ('electric_field_V_cm','transport','electron_transport','source_heavy','source_electrons') if 'snapshot__'+key not in a]
    if 'radiation__mean_4piJ' not in a:missing.append('mean_4piJ')
    if missing:
        p=long_path(folder)/ROOT_NAME/'Ограничения_восстановления.txt'
        p.write_text('Старое хранилище не содержит следующие данные; они не восстановлены и не заменены нулями: '+', '.join(missing)+'; прочие не сохранённые в NPZ глобальные и радиационные диагностики также недоступны.',encoding='utf-8')
    warning=Path(folder)/'Ошибка_разверток.txt'
    if manifest['errors']:warning.write_text('Часть разверток не сохранена. См. развертки/Ошибки_категорий.txt',encoding='utf-8')
    elif warning.exists():warning.unlink()
    return manifest,missing
