"""Resolve selected LS terms while retaining term-resolved input data.

In the absence of J-resolved collision data the final branches are divided
by statistical weight and each initial component inherits the LS cross section.
This is an explicit unpolarized approximation for the unresolved data.
"""
from itertools import product
import json
from pathlib import Path


HE_LI_DATASET = 'He_Li_penning'
DULITZ_DATASET = 'Dulitz2020'
STATISTICAL = 'LS-to-J statistical closure (final weights 2J+1; common initial LS cross section)'


def apply_level_split(rows, definition):
    """Replace one LS level with its explicitly sourced J components."""
    term_id = definition['term']
    if not any(row['id'] == term_id for row in rows):
        raise ValueError('Dulitz2020: в атомном банке нет исходного терма ' + term_id)
    result = []
    for row in rows:
        if row['id'] == term_id:
            result.extend(dict(row | component, g=component['two_j']+1, source=definition['source'])
                          for component in definition['components'])
        else:
            result.append(row)
    return result


def read_splits(config, elements, source_root):
    chemistry = config.get('chemistry', {})
    enabled = chemistry.get('enabled', config.get('schema') == 'MixtureKineticSlab-2.1')
    choices = chemistry.get('datasets', {})
    if not enabled or not isinstance(choices, dict) or choices.get(HE_LI_DATASET) != DULITZ_DATASET:
        return {}
    if not {'He', 'Li'} <= set(elements):
        raise ValueError('Для набора Dulitz2020 добавьте в состав He и Li.')
    file = Path(source_root) / 'data/elements/Li/Li_I_2p_fine_structure.json'
    data = json.loads(file.read_text(encoding='utf-8'))
    if data.get('schema') != 'FineStructure-1':
        raise ValueError('Неверная схема ' + str(file))
    return {data['term']: data}


def branches(splits, state):
    if state not in splits:
        return [(state, 1.)]
    components = splits[state]['components']
    total = sum(row['two_j']+1 for row in components)
    return [(row['id'], (row['two_j']+1)/total) for row in components]


def resolve_line(row, splits, states):
    lower, upper = row['lower'], row['upper']
    if lower not in splits and upper not in splits:
        yield row
        return
    resonance = upper in splits and splits[upper]['resonance_lower'] == lower
    for i, fraction in branches(splits, lower):
        for j, _ in branches(splits, upper):
            gap = states[j]['energy_cm1']-states[i]['energy_cm1']
            if gap <= 0:
                raise ValueError('Неверный порядок энергий линии ' + row['id'])
            source = splits[upper]['source'] if resonance else row['source']+'; '+STATISTICAL
            rate = splits[upper]['resonance_A_s'] if resonance else row['A_s']*fraction
            suffix = ':'.join(name.rsplit(':', 1)[-1] for name in (i, j) if name not in (lower, upper))
            yield dict(row, id=row['id']+':'+suffix, lower=i, upper=j, A_s=rate,
                       wavelength_nm=1e7/gap, wavelength_medium='vacuum', source=source)


def resolve_reactions(rows, selectors, bank):
    """Expand LS reactions touching a replaced term into J branches."""
    splits = getattr(bank, 'splits', {})
    if not splits:
        yield from rows
        return
    split_names = {}
    for term in splits:
        options = branches(splits, term)
        split_names[term] = options
        branch_ids = {ident for ident, _ in options}
        for name, selector in selectors.items():
            matches = {s['id'] for s in bank.states if all(s.get(k)==v for k, v in selector.items())}
            if matches == branch_ids:
                split_names[name] = options
    for row in rows:
        sides = ('reactants', 'products')
        entries = [(side, name, count) for side in sides for name, count in row[side].items()]
        if not any(name in split_names for _, name, _ in entries):
            yield row
            continue
        options = [split_names.get(name, [(name, 1.)]) for _, name, _ in entries]
        for assignment in product(*options):
            branch = dict(row, reactants={}, products={}, base_id=row['id'])
            weight = 1.
            suffixes = []
            for (side, name, count), (ident, fraction) in zip(entries, assignment):
                if name in split_names:
                    if count != 1:
                        raise ValueError('LS-to-J: требуется одна частица в расщеплённом терме в '+row['id'])
                    suffixes.append(ident.rsplit(':', 1)[-1])
                    if side == 'products':
                        weight *= fraction
                branch[side][ident] = branch[side].get(ident, 0)+count
            note = ' '.join(filter(None, (row.get('model_note'), STATISTICAL)))
            yield dict(branch, id=row['id']+':'+':'.join(suffixes), branch_weight=weight,
                       source=row['source']+'; '+STATISTICAL, model_note=note)
