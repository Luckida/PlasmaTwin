"""Local sequential validation. Run this file in VS Code, or use --quick."""
from pathlib import Path
import argparse
import hashlib
import importlib.metadata
import json
import os
import shutil
import subprocess
import sys
import time
from physics_checks import measure, save_table

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
REF=HERE/'physics_reference'
PY=sys.executable


def fingerprint():
    digest=hashlib.sha256()
    files=[PROJECT/'run.py',*HERE.glob('*.py')]
    for folder in (PROJECT/'src',PROJECT/'data',PROJECT/'configs',PROJECT/'experiments',REF):
        files.extend(p for p in folder.rglob('*') if p.is_file() and '__pycache__' not in p.parts
                     and p.suffix not in ('.pyc','.nbc','.nbi'))
    for p in sorted(files):
        digest.update(p.relative_to(PROJECT).as_posix().encode())
        digest.update(hashlib.sha256(p.read_bytes()).digest())
    digest.update((PY+sys.version).encode())
    for name in ('numpy','scipy','numba','matplotlib','threadpoolctl','mpmath'):
        try:digest.update(importlib.metadata.version(name).encode())
        except importlib.metadata.PackageNotFoundError:digest.update(b'absent')
    return digest.hexdigest()[:12]


def lock_file(folder):
    stream=(folder/'run.lock').open('a+b')
    try:
        if os.name=='nt':
            import msvcrt
            stream.seek(0)
            msvcrt.locking(stream.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import fcntl
            fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except OSError:
        stream.close()
        raise SystemExit('Эта серия уже запущена.')
    return stream


def prepare(folder):
    for p in REF.rglob('*'):
        if not p.is_file() or '__pycache__' in p.parts:continue
        dst=folder/p.relative_to(REF)
        dst.parent.mkdir(exist_ok=True,parents=True)
        if p.suffix=='.json':
            text=p.read_text(encoding='utf-8-sig').replace('<EXTRACTED_PLASMATWIN>',PROJECT.as_posix())
            dst.write_text(text.replace('<PHYSICS_VALIDATION>',folder.as_posix()),encoding='utf8')
        elif p.suffix=='.py' or not dst.exists():shutil.copyfile(p,dst)
    (folder/'logs').mkdir(exist_ok=True)
    guard=folder/'offline'
    guard.mkdir(exist_ok=True)
    (guard/'sitecustomize.py').write_text(
        "import sys\ndef offline(event,args):\n"
        "    if event in ('socket.connect','socket.getaddrinfo','socket.sendto'):\n"
        "        raise PermissionError('Network disabled during local validation')\n"
        "sys.addaudithook(offline)\n",encoding='utf8')
    env=dict(os.environ,PYTHONUTF8='1',PYTHONUNBUFFERED='1',PYTHONDONTWRITEBYTECODE='1',
             OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='2',
             MPLBACKEND='Agg',MPLCONFIGDIR=str(folder/'mpl'),NUMBA_CACHE_DIR=str(folder/'jit'),
             PYTHONPATH=os.pathsep.join(map(str,(guard,PROJECT/'src',HERE))))
    # A restricted Windows shell can reject Tcl's absolute installation path
    # even when the local Python distribution contains the required files.
    if os.name=='nt':
        probe=subprocess.run([PY,'-c','import tkinter; tkinter.Tcl()'],env=env,cwd=PROJECT,
                             stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        if probe.returncode and PROJECT.drive==folder.drive:
            for var,leaf in [('TCL_LIBRARY','tcl8.6'),('TK_LIBRARY','tk8.6')]:
                lib=Path(sys.base_prefix)/'tcl'/leaf
                if lib.is_dir():
                    local=PROJECT/'tcl'/leaf
                    shutil.copytree(lib,local,dirs_exist_ok=True)
                    env[var]=Path(os.path.relpath(local,PROJECT)).as_posix()
    return env


def tasks(folder,quick):
    jobs=[]
    def add(name,args,needs='',check='',cwd=PROJECT):
        jobs.append((name,list(map(str,[PY,*args])),needs.split(),check,cwd))
    def script(name,filename,*args,needs='',check='',root=True):
        p=folder/filename
        add(name,[p,*([PROJECT] if root else []),*args],needs,check,p.parent)
    def cli(name,config,output,needs='',full=False):
        add(name,[PROJECT/'run.py','--config',folder/config,'--output',folder/output,
                  '--progress','off'],needs,output+('/mixture_history.npz' if full else '/данные_для_графиков.npz'))
    add('startup',['-c','import numpy, scipy, matplotlib, mpmath, mixture_kinetics; print(numpy.__version__,scipy.__version__)'])
    script('kick','fields/phase_kick_counterexample.py',check='fields/phase_kick_counterexample.csv')
    script('thermal','transport/thermal.py',check='transport/thermal.csv')
    script('static','fields/validate_fields.py','static',check='fields/poisson_static.csv')
    script('inventory','chemistry/audit_inventory.py',check='chemistry/stoichiometry_inventory.csv')
    add('regression',[HERE/'tests_physics_revision.py'])
    for name,filename in [('e_only','e_only'),('source_e','e_0.5_mono'),('source_p','p_0.5_mono')]:
        cli(name,'transport/'+filename+'.json','transport/'+name)
    if quick:return jobs
    script('stream','transport/bench.py',check='transport/transport.csv')
    script('protons','transport/source_protons.py',check='transport/proton/pulse_history.csv')
    script('impact_pz','atomic/validate_momentum.py',check='atomic/electron_impact_directional_momentum.csv')
    script('decay','atomic/validate_atomic.py','rad',check='atomic/radiative_decay_timeseries.csv')
    script('impact','atomic/validate_atomic.py','impact',check='atomic/electron_impact_summary.csv')
    script('grid','atomic/validate_grid.py',needs='impact decay',check='atomic/electron_impact_grid_convergence.csv')
    script('detailed','atomic/validate_balance.py','detailed',check='atomic/detailed_balance.csv')
    script('rr','atomic/validate_balance.py','rr',check='atomic/radiative_recombination.csv')
    for name,filename,output in [('elastic_dt','ei_refinement','ei_fixed_time_refinement.csv'),('elastic','test_elastic','binary_results.csv')]:
        script(name,'elastic/'+filename+'.py','--source',PROJECT,root=False,check='elastic/'+output)
    script('bgk','fields/bgk_isolation.py',check='fields/bgk_isolation.csv')
    script('prescribed','fields/validate_fields.py','prescribed',check='fields/prescribed.csv')
    script('slab','fields/validate_fields.py','slab',check='fields/neutral_slab_profiles.csv')
    script('ballistic','fields/ballistic_reference.py',needs='slab',check='fields/neutral_slab_exact_ballistic_summary.csv')
    script('refine','fields/ballistic_refine.py',needs='slab',check='fields/ballistic_refinement.csv')
    for tag,sub in [('_small','fields/compact_grid/'),('','fields/')]:
        script('frequency'+tag,sub+'validate_fields.py','dynamic',check=sub+'plasma_frequency_fit.csv')
        script('crossings'+tag,sub+'check_oscillation_crossings.py',needs='frequency'+tag)
    script('fields_plot','fields/plot_fields.py',needs='frequency frequency_small prescribed slab static')
    for name,target in [('integrated','integrated'),('plasma','plasma'),
                        ('source_electrons_quick','electron_quick/sources'),
                        ('source_tests','sources'),('source_refine','source_refine'),
                        ('source_split_comparison','source_split_comparison')]:
        script(name,'transport/'+name+'.py',check='transport/'+target+'.csv')
    script('source_plot','transport/plot_sources.py',needs='protons source_tests')
    cli('hydrogen','transport/native_H_full.json','transport/hydrogen',full=True)
    script('native','transport/native_balances.py',folder/'transport/hydrogen',root=False,needs='hydrogen')
    script('chemistry','chemistry/validate_chemistry.py',check='chemistry/chemistry_summary.csv')
    script('mass','chemistry/mass_audit.py',needs='chemistry',check='chemistry/mass_audit.csv')
    script('spectra_prepare','spectra/configure_s8.py',check='spectra/stage8_kinetic_config.json')
    cli('spectra','spectra/stage8_kinetic_config.json','spectra/kinetic','spectra_prepare')
    script('spectrum_check','spectra/validate_s8.py',needs='spectra',check='spectra/stage8_checks.csv')
    for suffix in ('_quick',''):
        tag='spectrum_impact'+suffix
        sub='spectra/kinetic_eimpact'+suffix
        cli(tag,'spectra/stage8_kinetic_eimpact'+suffix+'_config.json',sub,'spectra_prepare')
        script(tag+'_check','spectra/validate_s8_eimpact.py',folder/sub,needs=tag+' spectrum_check',
               check='spectra/eimpact_spectral_metrics'+suffix+'.csv')
    script('figures','make_summary_figures.py',needs='stream thermal source_tests decay grid chemistry elastic_dt kick')
    for p in sorted(HERE.glob('tests_*.py')):
        if p.stem!='tests_physics_revision':
            add(p.stem,['-m','unittest','-v',p.stem])
    return jobs


def isolated_project(folder):
    """The original CLI rebuilds summaries and writes collision caches.
    Work on a private copy so neither step can change the input bank.
    """
    dst=folder/'model'
    dst.mkdir(exist_ok=True)
    for name in ('src','configs','cache','data','templates','examples','experiments',
                 'tools','verification','validation','docs'):
        src=PROJECT/name
        if src.is_dir():
            shutil.copytree(src,dst/name,dirs_exist_ok=True,
                            ignore=shutil.ignore_patterns('__pycache__','.kinetic_cache','*.pyc'))
    for src in PROJECT.iterdir():
        if src.is_file() and src.suffix.lower() in {'.py','.pyw','.bat','.ps1','.md','.txt','.json'}:
            shutil.copyfile(src,dst/src.name)
    (dst/'tests').mkdir(exist_ok=True)
    for src in HERE.glob('*.py'):
        shutil.copyfile(src,dst/'tests'/src.name)
    return dst


def main():
    global PROJECT,HERE
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true',help='Только быстрые проверки')
    parser.add_argument('--new',action='store_true',help='Новая серия без удаления прежней')
    parser.add_argument('--out',type=Path,default=HERE/'runs')
    args=parser.parse_args()
    base=args.out.resolve()
    key=fingerprint()
    base.mkdir(exist_ok=True,parents=True)
    with lock_file(base):
        current=base/(key+'.txt')
        if args.new or not current.exists():
            name=key+'-'+str(time.time_ns())[-9:]
            tmp=current.with_suffix('.tmp')
            tmp.write_text(name,encoding='utf8')
            tmp.replace(current)
        name=current.read_text(encoding='utf8').strip()
        if not name.startswith(key+'-') or not name[len(key)+1:].isdigit():
            raise SystemExit('Некорректный идентификатор серии')
        folder=base/name
        folder.mkdir(exist_ok=True)
        (base/'latest.txt').write_text(str(folder),encoding='utf8')
        print('Результаты',folder,flush=True)
        PROJECT=isolated_project(folder)
        HERE=PROJECT/'tests'
        env=prepare(folder)
        jobs=tasks(folder,args.quick)
        progress=folder/'progress.json'
        states=json.loads(progress.read_text(encoding='utf8')) if progress.exists() else {}
        def save():
            tmp=progress.with_suffix('.tmp')
            tmp.write_text(json.dumps(states,ensure_ascii=False,indent=2),encoding='utf8')
            tmp.replace(progress)
            save_table(folder/'execution.csv',[dict(step=k,**v) for k,v in states.items()])
            results=measure(folder,{k for k,v in states.items() if v['status']=='DONE'})
            save_table(folder/'physics_13.csv',results)
            return results
        rerun=set()
        for i,(job,cmd,needs,check,cwd) in enumerate(jobs,1):
            good=states.get(job,{}).get('status')=='DONE'
            if (good and not rerun.intersection(needs) and (not check or (folder/check).is_file())
                    and all(states.get(n,{}).get('status')=='DONE' for n in needs)):
                continue
            rerun.add(job)
            entry=states[job]=dict(status='RUNNING',seconds=0,code='',log='logs/'+job+'.log')
            if any(states[n]['status']!='DONE' for n in needs):
                entry.update(status='BLOCKED')
                save()
                continue
            print(f'[{i}/{len(jobs)}] {job}',flush=True)
            save()
            started=time.monotonic()
            try:
                with (folder/entry['log']).open('w',encoding='utf8') as output:
                    rc=subprocess.call(cmd,env=env,cwd=cwd,stdout=output,stderr=subprocess.STDOUT)
                ok=rc==0 and (not check or (folder/check).is_file())
                entry.update(status='DONE' if ok else 'ERROR',code=rc)
                if not ok:print('Ошибка, см.',entry['log'],flush=True)
            except KeyboardInterrupt:
                entry.update(status='INTERRUPTED')
                print('Остановлено. Тот же запуск продолжит серию.',flush=True)
                return 130
            except OSError as exc:
                entry.update(status='ERROR',code=str(exc))
            finally:
                entry['seconds']=round(time.monotonic()-started,3)
                save()
            if job=='startup' and entry['status']!='DONE':return 1
        results=save()
        counts={s:sum(r['status']==s for r in results) for s in ('PASS','FAIL','ERROR','PENDING')}
        errors=[j for j,*_ in jobs if states[j]['status']!='DONE']
        print('Критерии отчёта',counts,'Ошибки этапов',errors,flush=True)
        return int(bool(errors or counts['FAIL'] or counts['ERROR'] or (not args.quick and counts['PENDING'])))


if __name__=='__main__':
    raise SystemExit(main())
