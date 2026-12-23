"""Strictly opt-in, traceable physical-data candidates; never extrapolate."""
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from atomic_database import HC_EV_CM


SCHEMA = 'KineticCandidateBank-1'


def load_candidates(project_directory, bank_names, states):
    """Yield validated (initial, final, kind, cross section, provenance).

    Validation is deliberately independent of the existing compiled atomic bank.
    These are still candidate data, not automatically scientifically accepted data.
    """
    if not isinstance(bank_names, list) or not all(isinstance(name, str) for name in bank_names):
        raise ValueError('atomic_data.candidate_banks must be a list of names')
    if len(set(bank_names)) != len(bank_names):
        raise ValueError('Repeated candidate bank')
    base = Path(project_directory) / 'data' / 'candidate_banks'
    for name in bank_names:
        if not re.fullmatch(r'[a-z0-9_]+', name):
            raise ValueError('Unsafe candidate bank name: ' + name)
        folder = base / name
        manifest = json.loads((folder / 'manifest.json').read_text(encoding='utf-8'))
        if manifest.get('schema') != SCHEMA or manifest.get('id') != name:
            raise ValueError('Incorrect candidate bank schema: ' + name)
        if manifest.get('status') != 'experimental_opt_in_only':
            raise ValueError('Candidate bank must explicitly be experimental')
        for entry in manifest['transitions']:
            file_name = entry['file']
            if Path(file_name).name != file_name or not file_name.endswith('.csv'):
                raise ValueError('Invalid candidate filename: ' + file_name)
            path = folder / file_name
            if hashlib.sha256(path.read_bytes()).hexdigest() != entry['sha256']:
                raise ValueError('Candidate data SHA-256 mismatch: ' + file_name)
            if entry['kind'] != 'electron_excitation' or entry['units'] != 'cm2':
                raise ValueError('Unsupported candidate process or units: ' + entry['id'])
            lo, hi = entry['initial'], entry['final']
            if lo not in states or hi not in states:
                raise ValueError('Candidate states are not in atomic basis: ' + entry['id'])
            gap = (states[hi]['energy_cm1'] - states[lo]['energy_cm1']) * HC_EV_CM
            if gap <= 0 or abs(gap - float(entry['threshold_eV'])) > 1e-6:
                raise ValueError('Candidate threshold incompatible with loaded levels: ' + entry['id'])
            with path.open(encoding='utf-8-sig', newline='') as stream:
                rows = list(csv.DictReader(stream, delimiter=';'))
            if not all(row['id'] == entry['id'] for row in rows):
                raise ValueError('Inconsistent candidate IDs: ' + entry['id'])
            table = np.array([[float(row['energy_eV']), float(row['sigma_cm2'])] for row in rows])
            if (len(table) < 2 or not np.all(np.isfinite(table)) or np.any(table < 0)
                    or np.any(np.diff(table[:, 0]) <= 0) or table[0, 0] < gap - 1e-6):
                raise ValueError('Invalid candidate sigma(E) table: ' + entry['id'])
            source = f"{entry['source']}; opt-in candidate; source SHA256={entry['sha256']}"
            yield lo, hi, 'excitation', table, source
