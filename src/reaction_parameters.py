"""Element-owned numerical banks with a reader for legacy reaction folders."""
from collections import defaultdict
from dataclasses import dataclass
from functools import cached_property
import csv
import json
from pathlib import Path


SCHEMA = 'ElementReactionParameters-1'


def read_table(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, delimiter=';'))


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def expand_tables(tables, x_name, y_name):
    """Expand numeric pairs only at the boundary to existing CSV readers."""
    for ident, table in tables.items():
        header = {key: value for key, value in table.items() if key != 'points'}
        for x, y in table['points']:
            yield dict(header, id=ident, **{x_name: x, y_name: y})


@dataclass
class ParticleDataset:
    document: dict
    path: Path
    files: tuple
    rates: dict
    cross: dict
    omissions: list


@dataclass
class PhotonDataset:
    document: dict
    path: Path
    tables: dict | None = None

    def table(self, name):
        if Path(name).name != name:
            raise ValueError('Таблица должна быть в наборе фотохимии: ' + name)
        if self.tables is None:
            return read_table(self.path.parent / name)
        table = self.tables[name]
        return [dict(zip(table['columns'], row)) for row in table['rows']]


class ReactionParameters:
    def __init__(self, atomic_directory, reaction_directory):
        self.atomic_directory = Path(atomic_directory).resolve() if atomic_directory else None
        self.reaction_directory = Path(reaction_directory).resolve()
        self._elements = {}

    def element(self, directory, symbol):
        if directory is None:
            return None
        path = directory / symbol / 'reactions.json'
        if path not in self._elements:
            if not path.is_file():
                self._elements[path] = None
            else:
                data = read_json(path)
                if data.get('schema') != SCHEMA or data.get('element') != symbol:
                    raise ValueError('Неверный файл параметров элемента: ' + str(path))
                self._elements[path] = data
        return self._elements[path]

    def atomic_stage(self, species, manifest):
        data = self.element(self.atomic_directory, species.element)
        stage = data.get('atomic_stages', {}).get(species.key) if data else None
        if stage and stage['catalogue_selection_sha256'] == manifest.get('catalogue_selection_sha256'):
            return stage
        return None

    @cached_property
    def _chemical_owners(self):
        # A custom chemistry directory continues to support the legacy
        # format. An ordinary data/reactions folder uses sibling elements.
        directory = self.reaction_directory.with_name('elements')
        if self.reaction_directory.name != 'reactions':
            return []
        result = []
        for path in sorted(directory.glob('*/reactions.json')):
            result.append((path, self.element(directory, path.parent.name)))
        return result

    @cached_property
    def particles(self):
        datasets = {}
        for path, data in self._chemical_owners:
            for name, group in data.get('particle_datasets', {}).items():
                if name in datasets:
                    raise ValueError('Два владельца набора реакций: ' + name)
                rates = _group_by_id(group.get('rate_coefficients', []))
                cross = _group_by_id(expand_tables(group.get('cross_sections', {}), 'energy_eV', 'sigma_cm2'))
                datasets[name] = ParticleDataset(group['network'], path, (path,), rates, cross, group.get('omissions', []))
        for path in sorted(self.reaction_directory.glob('*/reactions.json')):
            name = path.parent.name
            if name in datasets:
                continue
            folder = path.parent
            rates = _optional_table(folder / 'rate_coefficients.csv')
            cross = _optional_table(folder / 'cross_sections.csv')
            omissions = _optional_table(folder / 'unsupported.csv')
            files = tuple(p for p in sorted(folder.iterdir()) if p.is_file())
            datasets[name] = ParticleDataset(read_json(path), path, files, _group_by_id(rates), _group_by_id(cross), omissions)
        return [datasets[name] for name in sorted(datasets)]

    @cached_property
    def photons(self):
        datasets = {}
        for path, data in self._chemical_owners:
            for name, group in data.get('molecular_photo_datasets', {}).items():
                if name in datasets:
                    raise ValueError('Два владельца набора фотохимии: ' + name)
                datasets[name] = PhotonDataset(group['network'], path, group['tables'])
        for path in sorted(self.reaction_directory.glob('*/photoreactions.json')):
            if path.parent.name not in datasets:
                datasets[path.parent.name] = PhotonDataset(read_json(path), path)
        return [datasets[name] for name in sorted(datasets)]


def _optional_table(path):
    return read_table(path) if path.is_file() else []


def _group_by_id(rows):
    result = defaultdict(list)
    for row in rows:
        result[row['id']].append(row)
    return dict(result)
