"""Run the same experiment on a grid of cylinder designs and rank predictions."""
import argparse
from copy import deepcopy
from itertools import product
import json
from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory

from atomic_database import write_csv, write_json
from cylinder import Cylinder, keys, positive
from mixture_kinetics import MixtureSlab
from progress import progress_from_config


def design_grid(design):
    keys(design, ('length_cm', 'diameter_cm', 'volume_cm3', 'length_to_diameter',
                  'metric', 'direction', 'allow_incomplete_data'), 'chamber.design')
    if {'volume_cm3', 'length_to_diameter'} & set(design):
        if {'length_cm', 'diameter_cm'} & set(design):
            raise ValueError('Перебирайте L и D или объём и L/D.')
        x, y = 'volume_cm3', 'length_to_diameter'
    else:
        x, y = 'length_cm', 'diameter_cm'

    def values(name):
        options = design.get(name)
        if not isinstance(options, list) or not options:
            raise ValueError(f'design.{name}: требуется непустой список.')
        return list(dict.fromkeys(positive(value, name) for value in options))

    left, right = values(x), values(y)
    if len(left) * len(right) > 120:
        raise ValueError('Разбейте перебор на серии до 120 вариантов.')
    for a, b in product(left, right):
        if x == 'volume_cm3':
            diameter = (4 * a / (pi * b))**(1 / 3)
            yield Cylinder(diameter * b, diameter)
        else:
            yield Cylinder(a, b)


def scan(config, root, output, progress):
    chamber = config.get('chamber')
    if not isinstance(chamber, dict) or 'design' not in chamber:
        raise ValueError('Для подбора задайте блок chamber.design.')
    design = chamber['design']
    candidates = list(design_grid(design))
    metric = design.get('metric', 'optics:equivalent_width_nm:time_integral')
    direction = design.get('direction', 'max')
    allow_incomplete = design.get('allow_incomplete_data', False)
    if not isinstance(metric, str) or not metric or direction not in ('min', 'max') or type(allow_incomplete) is not bool:
        raise ValueError('design: задайте имя метрики, направление min/max и булево allow_incomplete_data.')
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    best = None
    best_score = None
    best_model = None
    for i, geometry in enumerate(candidates, start=1):
        progress.start('Подбор камеры', f'Вариант {i}/{len(candidates)}', f'L={geometry.length_cm:.4g} см, D={geometry.diameter_cm:.4g} см')
        row = dict(candidate=i, **geometry.metadata(), metric=metric, direction=direction, score='',
                   peak_equivalent_width_nm='', integral_emission_W_s_cm2_sr='', peak_collector_current_A='',
                   status='', detail='')
        cfg = deepcopy(config)
        cfg['chamber'].update(length_cm=geometry.length_cm, diameter_cm=geometry.diameter_cm)
        try:
            model = MixtureSlab(cfg, root, progress)
            model.solve()
            data = model.twin.evaluate()
            metrics = model.twin.metrics(data)
            if metric not in metrics:
                row.update(status='undefined_metric', detail='Доступные метрики: ' + ', '.join(sorted(metrics)))
                rows.append(row)
                continue
            value = metrics[metric]
            collector = model.walls.collector
            row.update(score=value, peak_equivalent_width_nm=metrics['optics:equivalent_width_nm:peak_abs'],
                       integral_emission_W_s_cm2_sr=metrics['optics:emission_W_cm2_sr:time_integral'],
                       peak_collector_current_A=metrics[f"collector:{collector['id']}:current_A:peak_abs"] if collector else '')
            # Reject a geometry if either the gas+surface or the local kinetic audit fails.
            failed = [key for key, status in data['quality'].items() if key.endswith('_status') and status == 'failed']
            failed.extend(model.twin.core_balance_failures())
            issues = sorted(model.data_issues | model.chemistry.gaps)
            if failed:
                row.update(status='balance_failed', detail=', '.join(failed))
            elif issues:
                row.update(status='incomplete_data', detail=' | '.join(issues))
            else:
                row['status'] = 'ok'
            score = value if direction == 'max' else -value
            if not failed and (not issues or allow_incomplete) and (best_score is None or score > best_score):
                best = row
                best_score = score
                best_model = model
        except (ValueError, OSError, KeyError, RuntimeError) as error:
            row.update(status='error', detail=str(error))
        rows.append(row)
    write_csv(output / 'geometry_scan.csv', rows, list(rows[0]))
    best_dir = None
    if best_model is not None:
        candidate = output / 'best_run'
        suffix = 2
        while candidate.exists():
            candidate = output / f'best_run_{suffix}'
            suffix += 1
        with TemporaryDirectory(prefix='staging_', dir=output) as staging:
            temporary = Path(staging) / 'results'
            best_model.export(temporary)
            temporary.rename(candidate)
        best_dir = candidate.name
    write_json(output / 'best_geometry.json',
               dict(best=best, compared_candidates=len(rows), metric=metric, direction=direction, best_run=best_dir))
    if best_model is None:
        progress.done('Нет пригодного варианта. Проверьте таблицу подбора.')
        return 2
    print(f"Выбран вариант {best['candidate']}: L={best['length_cm']:.6g} см, "
          f"D={best['diameter_cm']:.6g} см, метрика={best['score']:.6g}", flush=True)
    progress.done(str(output))
    return 0 if best['status'] == 'ok' else 2


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('scan',))
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--progress', choices=('text', 'json', 'off'))
    args = parser.parse_args(argv)
    path = args.config.resolve()
    cfg = json.loads(path.read_text(encoding='utf-8-sig'))
    output = args.output or path.parent / cfg.get('output_directory', 'output_mixture') / 'geometry_scan'
    return scan(cfg, path.parent, output, progress_from_config(cfg, args.progress))
