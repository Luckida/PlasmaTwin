"""Regression tests for the 2.8.9 development stage.

Scientific candidate data are opt-in, never used by the baseline presets.
"""
from copy import deepcopy
import json
import tempfile
from pathlib import Path
import unittest

import numpy as np

from candidate_banks import load_candidates
from mixture_data import MixtureData
from mixture_kinetics import MixtureSlab

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / 'configs'


class PoissonRegressionTests(unittest.TestCase):
    def test_tridiagonal_matches_dense_reference(self):
        rng = np.random.default_rng(1701)
        for count in (1, 2, 3, 7, 40):
            for left, right in ((0., 0.), (2.5, -1.25)):
                obj = MixtureSlab.__new__(MixtureSlab)
                obj.cells = count
                obj.dz = 0.012 / count  # cm
                obj.cfg = {'electric_field': {'mode': 'poisson', 'left_potential_V': left,
                                               'right_potential_V': right}}
                obj.bound = {'kind': 'vacuum'}
                obj.charges = np.array([1.])
                obj.P = rng.random((count, 1, 1, 1)) * 1e10
                obj.F = (rng.random((count, 2, 3)) * 1e9)
                got = obj.field_E()
                rho = (obj.n @ obj.charges - obj.F.sum(axis=(1, 2))) * 1.602176634e-19 * 1e6
                dz = obj.dz * .01
                A = 2*np.eye(count) - np.eye(count, k=1) - np.eye(count, k=-1)
                A[0, 0] += 1
                A[-1, -1] += 1
                b = rho * dz**2 / 8.8541878128e-12
                b[0] += 2*left
                b[-1] += 2*right
                p = np.linalg.solve(A, b)
                faces = np.r_[-2*(p[0] - left)/dz, -np.diff(p)/dz, -2*(right - p[-1])/dz]
                wanted = .5 * (faces[:-1] + faces[1:]) / 100
                np.testing.assert_allclose(got, wanted, rtol=1e-10, atol=1e-9)


class CandidateBankTests(unittest.TestCase):
    def setUp(self):
        path = ROOT/'data/elements/C/C_0_n9/levels.csv'
        import csv
        with path.open(encoding='utf-8-sig', newline='') as stream:
            self.states={x['id']:dict(energy_cm1=float(x['energy_cm1']))
                         for x in csv.DictReader(stream, delimiter=';')}

    def test_candidate_three_forward_and_microreversibility(self):
        records = list(load_candidates(ROOT, ['ci_bsr_3p_2013'], self.states))
        self.assertEqual(len(records), 3)
        g = {'C_0:L001': 1, 'C_0:L002': 3, 'C_0:L003': 5}
        for lo, hi, kind, table, source in records:
            self.assertEqual(kind, 'excitation')
            self.assertIn('opt-in candidate', source)
            self.assertLess(table[0, 0], table[-1, 0])
            self.assertLessEqual(table[-1, 0], 3.51)
            gap=(self.states[hi]['energy_cm1']-self.states[lo]['energy_cm1'])*1.2398419843320026e-4
            incoming=table[:, 0]
            outgoing=incoming-gap
            inverse=(g[lo]/g[hi])*incoming/outgoing*table[:, 1]
            np.testing.assert_allclose(g[lo]*incoming*table[:, 1],
                                       g[hi]*outgoing*inverse, rtol=1e-12)

    def test_baseline_untouched_and_candidate_opt_in(self):
        cfg=json.loads((CONFIG/'twin_cylinder_C_O_partners.json').read_text(encoding='utf-8'))
        self.assertNotIn('candidate_banks', cfg['atomic_data'])
        base=MixtureData(cfg, CONFIG)
        key=('C_0:L001','C_0:L002','excitation')
        self.assertNotIn(key, base.cross)
        cfg['atomic_data']['candidate_banks']=['ci_bsr_3p_2013']
        enriched=MixtureData(cfg, CONFIG)
        self.assertIn(key, enriched.cross)
        self.assertIn(('C_0:L002','C_0:L001','deexcitation'), enriched.cross)
        self.assertEqual(sum(k[2]=='excitation' and k[0].startswith('C_0:')
                             and k[1].startswith('C_0:') for k in enriched.cross), 3)

    def test_opt_in_model_compiles_real_collision_channels(self):
        cfg=json.loads((CONFIG/'twin_cylinder_C_O_partners_BSR_CI.json').read_text(encoding='utf-8'))
        self.assertTrue(cfg['processes']['electron_bound_bound'])
        model=MixtureSlab(cfg, CONFIG)
        forward=['CE:C_0:L001->C_0:L002', 'CE:C_0:L001->C_0:L003',
                 'CE:C_0:L002->C_0:L003']
        reverse=['CE:C_0:L002->C_0:L001', 'CE:C_0:L003->C_0:L001',
                 'CE:C_0:L003->C_0:L002']
        ids={row['id'] for row in model.channels}
        self.assertTrue(set(forward+reverse).issubset(ids))
        for ident in forward:
            idx=next(j for j,k in enumerate(model.impact) if model.channels[k]['id']==ident)
            self.assertTrue(np.any(model.sv[idx]>0))
            self.assertTrue(np.any(model.xs_unknown[idx]))
        self.assertIn('unverified experimental candidate bank: ci_bsr_3p_2013', model.data_issues)

    def test_reject_bad_bank_name_and_bad_checksum(self):
        with self.assertRaises(ValueError):
            list(load_candidates(ROOT,['../etc'],self.states))
        with tempfile.TemporaryDirectory() as temp:
            folder=Path(temp)/'data/candidate_banks/ci_bsr_3p_2013'
            folder.mkdir(parents=True)
            manifest=json.loads((ROOT/'data/candidate_banks/ci_bsr_3p_2013/manifest.json').read_text(encoding='utf-8'))
            (folder/'manifest.json').write_text(json.dumps(manifest),encoding='utf-8')
            (folder/'BSR-CI-F9d.csv').write_text('tampered',encoding='utf-8')
            with self.assertRaisesRegex(ValueError,'SHA-256 mismatch'):
                list(load_candidates(temp,['ci_bsr_3p_2013'],self.states))


if __name__ == '__main__':
    unittest.main()
