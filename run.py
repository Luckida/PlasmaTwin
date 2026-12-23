"""Single project entry point: model, GUI, data import, plotting or tests."""
from pathlib import Path
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))


def load_launcher():
    required = ('VERSION.txt', 'requirements.txt', 'configs/gas_probe.json',
                'src/launcher.py', 'src/project_version.py', 'src/grid_validation.py',
                'src/progress.py', 'src/mixture_kinetics.py')
    missing = [name for name in required if not (ROOT/name).is_file()]
    if missing:
        files = '\n'.join('  '+name for name in missing)
        raise RuntimeError(f'Неполная папка Plasma kinetics\n{ROOT}\n'
                           f'Не найдены файлы\n{files}\n'
                           'Распакуйте полный ZIP в отдельную папку и запустите её START_WINDOWS.bat.')
    import launcher
    return launcher


def main():
    args=sys.argv[1:]
    if args and args[0]=='slices':
        if len(args)!=2:sys.exit('Использование: python run.py slices ПАПКА_РЕЗУЛЬТАТОВ')
        from result_slices import restore_slices
        manifest,missing=restore_slices(args[1])
        print(f"Сохранено категорий: {len(manifest['categories'])}; ошибок: {len(manifest['errors'])}")
        if missing:print('Не сохранены в старом NPZ: '+', '.join(missing))
        return 1 if manifest['errors'] else 0
    if args and args[0]=='twin':
        from twin_scan import main as execute
        return execute(args[1:])
    if args and args[0]=='data':
        from data_import import main as execute
        return execute(args[1:])
    if args and args[0]=='plot':
        if len(args)>1 and (Path(args[1])/'данные_для_графиков.npz').is_file():
            from result_plot_cli import main as execute
            return execute(args[1:])
        return subprocess.call([sys.executable,str(ROOT/'src/plot_mixture.py'),*args[1:]],cwd=ROOT)
    if args and args[0]=='test':
        environment=dict(os.environ)
        environment['PYTHONPATH']=os.pathsep.join([str(ROOT/'src'),str(ROOT/'tests'),environment.get('PYTHONPATH','')])
        return subprocess.call([sys.executable,'-m','unittest','discover','-s',str(ROOT/'tests'),'-p','tests_*.py','-v'],cwd=ROOT,env=environment)
    if args==['--check-startup']:
        print(f'Plasma kinetics {load_launcher().VERSION} — файлы запуска и импорт интерфейса проверены.')
        return 0
    if args==['--gui']:
        load_launcher().main()
        return 0
    from mixture_kinetics import main as execute
    return execute(args)


if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,OSError,KeyError,RuntimeError) as exc:sys.exit('Ошибка: '+str(exc))
