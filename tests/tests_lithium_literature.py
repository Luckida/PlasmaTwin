"""Regression checks for the lithium literature extension and its domains."""
import json
from pathlib import Path
import unittest

from numba.typed import List
import numpy as np

from kinetic_kernels import build_rr, kernel_threads
from mixture_chemistry import rate_fit
from mixture_kinetics import MixtureSlab
from mixture_photo import bundled_level_tables
from progress import Progress


ROOT = Path(__file__).resolve().parents[1]


class LithiumLiterature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        configs = ROOT/'configs'
        cfg = json.loads((configs/'mixture_H_Li_Barklem2003.json').read_text())
        cfg['atomic_data']['local_tables'] = True
        cfg['chemistry']['datasets']['Hplus_Li_excitation'] = 'SW99'
        cls.model = MixtureSlab(cfg, configs, Progress('off'))
        cls.reactions = {r['id']:r for r in cls.model.chemistry.reactions}

    def test_new_levels_have_cascades_and_ground_excitation_tables(self):
        model = self.model
        li = [s for s in model.states if s['element']=='Li' and s['charge']==0]
        high = {s['id'] for s in li if s['n']>4}
        self.assertEqual(len(li),24)
        self.assertEqual(len(high),15)
        self.assertEqual(sum(row['upper'] in high for row in model.data.lines),80)
        reachable = {s['id'] for s in li if s['n']<=4}
        for row in sorted(model.data.lines,key=lambda r:model.data.by[r['upper']]['energy_cm1']):
            if row['lower'] in reachable:
                reachable.add(row['upper'])
        self.assertTrue(high <= reachable)
        for ident in ['Li_0:L007','Li_0:L011','Li_0:L015','Li_0:L019','Li_0:L022','Li_0:L025']:
            table = model.data.cross[('Li_0:L001',ident,'excitation')]
            self.assertGreater(table[-1,0],2999.9)
            self.assertGreater(table[-1,1],0.)
            self.assertIn((ident,'Li_0:L001','deexcitation'), model.data.cross)
        self.assertIn(('Li_1:L001','Li_2:ground','ionization'), model.data.cross)

    def test_thermal_channels_and_proton_sigma_are_distinct(self):
        bba = [r for k,r in self.reactions.items() if k.startswith('BBA03:')]
        self.assertEqual(len(bba),74)
        self.assertTrue(all('fits' in row and 'cross' not in row for row in bba))
        pair = self.reactions['BBA03:3s->H-+Li+']
        self.assertAlmostEqual(rate_fit(pair['fits'],4000)/5.53e-10,1.)
        with self.assertRaises(ValueError):
            rate_fit(pair['fits'],1000)
        direct = self.reactions['SW99:Hplus_Li:2p->3s']
        inverse = self.reactions['SW99:Hplus_Li:3s->2p']
        e,sigma = direct['cross'].T
        er,sr = inverse['cross'].T
        self.assertEqual(len(e),500)
        self.assertAlmostEqual(e[0],1000*1.008*6.94/(1.008+6.94))
        np.testing.assert_allclose(er,e+direct['q'])
        np.testing.assert_allclose(sr,3*e/er*sigma,rtol=1e-12,atol=0)

    def test_excited_photo_tables_and_bounded_milne_kernel(self):
        tables,_ = bundled_level_tables({'Li'}, ROOT/'data/elements')
        d1,d2 = (tables[f'Li_0:2p_{j}_2'][0] for j in (1,3))
        self.assertAlmostEqual(d1[0,1]/1e-18,16.5)
        self.assertAlmostEqual(d2[0,1]/1e-18,19.2)
        self.assertGreater(tables['Li_0:L005'][0][0,0],0.)
        with kernel_threads(1):
            rate,_,_ = build_rr(np.array([.02,.2,1.]), np.array([1.5]), np.array([1.]),
                                 List([np.array([1.6,2.0])]), List([np.array([1e-17,2e-18])]),
                                 np.array([1.,1.5,2.,3.]), 6.62607015e-27, 2.99792458e10)
        self.assertEqual(rate[0,0],0.)
        self.assertGreater(rate[0,1],0.)
        self.assertEqual(rate[0,2],0.)


if __name__ == '__main__':
    unittest.main()
