"""Rebuild the optional Dulitz 2020 He*–Li classical-capture data."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


BANK = Path(__file__).resolve().parents[1] / 'data/reactions/He--Li'
HARTREE_EV = 27.211386245988
BOHR_CM = 5.29177210903e-9
POWERS = (6, 8, 10)
PREFIX = 'D20:HeLi:'


def capture_sigma(energy_eV, pair):
    """Barrier radius and impact parameter from Eq. (3), in atomic units."""
    if pair['weight'] == 0:
        return 0.
    terms = list(zip(POWERS, pair['C_6_8_10_au']))
    energy = energy_eV/HARTREE_EV

    def height(radius):
        return sum((n/2-1)*c/radius**n for n, c in terms)-energy

    radius = brentq(height, 4., 100.)
    b2 = radius**2*(1+sum(c/radius**n for n, c in terms)/energy)
    return math.pi*b2*BOHR_CM**2*pair['weight']


def main():
    data = json.loads((BANK/'dulitz2020_capture.json').read_text(encoding='utf-8'))
    energy = data['comparison_energy_eV']
    energies = np.unique(np.r_[np.geomspace(*data['energy_range_eV'], 81), energy])
    reference = capture_sigma(energy, data['pairs'][0])
    reaction_file = BANK/'reactions.json'
    network = json.loads(reaction_file.read_text(encoding='utf-8'))
    group = 'He_Li_penning'
    network.setdefault('default_datasets', {})[group] = 'Sixt2023'
    reactions = [row for row in network['reactions'] if not row['id'].startswith(PREFIX)]
    for row in reactions:
        if row['id'] in ('S23:He1S_Li:PI_model', 'S23:He3S_Li:PI_model'):
            row.update(alternative_group=group, alternative='Sixt2023')
    cross_file = BANK/'cross_sections.csv'
    with cross_file.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter=';')
        fields = reader.fieldnames
        points = [row for row in reader if not row['id'].startswith(PREFIX)]
    for pair in data['pairs']:
        ratio = capture_sigma(energy, pair)/reference
        if abs(ratio-pair['capture_ratio_table_III']) > 0.005:
            raise ValueError(f"Table III disagreement for pair {pair['i']}: {ratio}")
        ident = f"{PREFIX}{pair['i']}"
        note = data['model']
        if not pair['weight']:
            note += ' Ideal S and Lambda conservation gives zero; Table I gives an experimental upper limit only.'
        reactions.append(dict(id=ident, kind='penning', reactants={pair['helium']:1, pair['lithium']:1},
                              products={'He':1, 'Li+':1, 'e':1}, cross_section_id=ident,
                              coefficient_convention='unordered_cross_section', source=data['source'],
                              model_note=note, estimated=True, alternative_group=group, alternative='Dulitz2020'))
        for e in energies:
            points.append(dict(id=ident, energy_eV=float(e), sigma_cm2=capture_sigma(e, pair),
                               energy_frame='centre_of_mass', units='cm2', source=data['source']))
    network['reactions'] = reactions
    reaction_file.write_text(json.dumps(network, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    with cross_file.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fields, delimiter=';')
        writer.writeheader()
        writer.writerows(points)


if __name__ == '__main__':
    main()
