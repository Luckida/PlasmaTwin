"""Check the actual He–Li table and the opt-in J-resolved reaction network."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

import numpy as np

from atomic_database import HC_EV_CM
from mixture_kinetics import MixtureSlab
from progress import Progress
from result_store import state_caption


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'configs'
J1, J3 = 'Li_0:2p_1_2', 'Li_0:2p_3_2'
TERM = 'Li_0:L002'


class DulitzHeLi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cfg = json.loads((DATA/'mixture_He_Li_Dulitz2020.json').read_text(encoding='utf-8'))
        cfg['atomic_data']['local_tables'] = True
        cfg['processes']['charge_exchange'] = True
        cls.model = MixtureSlab(cfg, DATA, Progress('off'))
        baseline = deepcopy(cfg)
        baseline['chemistry'].pop('datasets')
        baseline['initial_cm3'][TERM] = sum(baseline['initial_cm3'].pop(ident) for ident in (J1,J3))
        baseline['diagnostics'].pop('reaction_levels')
        cls.baseline = MixtureSlab(baseline, DATA, Progress('off'))

    def test_fine_structure_and_lines_have_distinct_ids_and_captions(self):
        data = self.model.data
        self.assertIn(TERM, self.baseline.index)
        self.assertNotIn(TERM, data.index)
        for ident, weight, energy, line in [(J1,2,14903.622,'D1'), (J3,4,14903.957,'D2')]:
            self.assertEqual(data.by[ident]['g'], weight)
            self.assertEqual(data.by[ident]['excitation_eV'], energy*HC_EV_CM)
            self.assertIn(line, state_caption(data.by[ident]))
            transition = next(row for row in self.model.lines if row['upper']==ident and row['lower']=='Li_0:L001')
            self.assertEqual(transition['A_s'], 3.69e7)
            self.assertIsNotNone(transition['optical'])

    def test_capture_ratios_and_replacement_of_alternative(self):
        reactions = {row['id']:row for row in self.model.chemistry.reactions}
        self.assertNotIn('S23:He1S_Li:PI_model', reactions)
        self.assertNotIn('S23:He3S_Li:PI_model', reactions)
        self.assertTrue(all(row['id'] not in reactions for row in self.baseline.chemistry.reactions
                            if row['id'].startswith('S23:')))
        sigmas = []
        for i in range(1,7):
            row = reactions[f'D20:HeLi:{i}']
            self.assertTrue(row['estimated'])
            self.assertEqual(row['products']['e'], 1)
            self.assertIn('Li_1:L001', row['products'])
            self.assertEqual(row['cross'][0,0], 0.01)
            self.assertEqual(row['cross'][-1,0], 0.10)
            sigmas.append(np.interp(0.044, row['cross'][:,0], row['cross'][:,1]))
        np.testing.assert_allclose(np.array(sigmas)/sigmas[0], [1,0,.68,.28,0,.17], atol=.005)

    def test_unresolved_input_channels_are_not_double_counted(self):
        data = self.model.data
        old = self.baseline.data.cross[('Li_0:L001',TERM,'excitation')]
        for ident, weight in [(J1,1/3), (J3,2/3)]:
            new = data.cross[('Li_0:L001',ident,'excitation')]
            np.testing.assert_allclose(new[:,1], old[:,1]*weight, rtol=1e-12, atol=0)
            self.assertIn((ident,'Li_0:L001','deexcitation'), data.cross)
        baseline = [r for r in self.baseline.chemistry.reactions if r['id'].startswith('BR15:')]
        expanded = [r for r in self.model.chemistry.reactions if r.get('base_id','').startswith('BR15:')]
        self.assertTrue(expanded)
        for row in baseline:
            branches = [r for r in expanded if r['base_id']==row['id']]
            if TERM in row['products']:
                self.assertEqual(len(branches), 2)
                np.testing.assert_allclose(sum(r['cross'][:,1] for r in branches), row['cross'][:,1], rtol=1e-12, atol=0)


if __name__ == '__main__':
    unittest.main()
