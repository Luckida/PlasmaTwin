"""Checks of the new network in the chamber, including its instrument model."""
import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from mixture_kinetics import MixtureSlab
from mixture_chemistry import rate_fit
from chemistry_kernels import products, products_numpy
from kinetic_backend import TypedList
from particle_kinetics import PhaseGrid
from result_store import kinetic_residuals


ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / 'configs'


def preset(name='twin_cylinder_CO2'):
    return json.loads((CONFIG / (name + '.json')).read_text(encoding='utf-8'))


def isolated(c, components, *processes):
    c['gas']['components'] = [dict(species=name, density_cm3=density) for name, density in components.items()]
    enabled = {name: False for name in c['processes']}
    for name in ('electron_dissociation', 'molecular_ionization', 'dissociative_ionization', 'dissociative_attachment',
                 'molecular_photodissociation', 'molecular_photoionization'):
        enabled[name] = False
    for name in processes:
        enabled[name] = True
    c['processes'] = enabled
    c['level_selection']['forced_levels'] = []
    c['chamber'].update(pump_speed_L_s=0., feeds=[])
    c['chamber']['diagnostics'] = {'plots': False}
    c['chamber'].pop('filament', None)
    c['chamber'].pop('collector', None)
    c['chamber'].pop('design', None)
    c['particle_boundary']['walls'] = {face: dict(electron_absorption_probability=0., quenching_probability=0.,
                                                  neutralization_probability=0.) for face in ('left','right','side')}
    return c


def density(model, name):
    return float(model.n[:,model.data.resolve(name)].sum())


class CarbonOxygenTests(unittest.TestCase):
    def check_balance(self, model, snapshot, relative=1e-9):
        self.assertLess(abs(snapshot['charge']), relative * model.initial_nuclei.sum())
        self.assertLess(float(abs(snapshot['nuclei']).max()), relative * model.initial_nuclei.sum())
        self.assertLess(abs(snapshot['energy']), relative * abs(model.initial_energy))

    def electron_run(self, kinds, allowed_ids, energy_min, energy_max):
        c = isolated(preset(), {'CO2': 2.e11}, *kinds)
        c['radiation']['enabled'] = False
        c['electron_initial']['density_cm3'] = 2.e8
        file = ROOT / 'data/reactions/C--O/reactions.json'
        c['chemistry']['disabled_ids'] = [row['id'] for row in json.loads(file.read_text())['reactions']
                                          if row['id'] not in allowed_ids]
        m = MixtureSlab(c, CONFIG)
        m.F[0].fill(0.)
        bins = np.flatnonzero((m.ge.e >= energy_min) & (m.ge.e <= energy_max))
        self.assertTrue(len(bins), m.ge.e)
        m.F[0, bins[0]] = 2.e8 * m.ge.wmu
        m.initial_F = m.F.copy()
        m._reset()
        psi = np.zeros_like(m.energy)
        m._local(0, 4e-8, psi)
        snap = m.snapshot(0.)
        self.check_balance(m, snap)
        self.assertTrue(np.all(m.F >= 0.))
        self.assertTrue(np.all(m.P >= 0.))
        return m, {r['id']: float(snap['integral'][0, k]) for k, r in enumerate(m.channels)}

    def test_electron_ionization_four_and_five_products(self):
        ids = ['CO2:e-ion', 'CO2:e-frag:CO+', 'CO2:e-frag:O+', 'CO2:e-frag:C+']
        m, rate = self.electron_run(('molecular_ionization','dissociative_ionization'), ids, 35., 85.)
        self.assertTrue(all(rate[k] > 0 for k in ids))
        for react, state in zip(ids, ('CO2+','CO+','O+','C+')):
            self.assertAlmostEqual(density(m, state) / rate[react], 1., places=12)
        self.assertAlmostEqual(density(m, 'O') / (rate[ids[1]] + rate[ids[2]] + 2 * rate[ids[3]]), 1., places=12)
        self.assertAlmostEqual((m.F.sum() - 2e8) / sum(rate[k] for k in ids), 1., places=9)

    def test_neutral_branch_and_attachment_are_distinct(self):
        n = ['CO2:e-diss','CO2:e-diss:O1S']
        m, rate = self.electron_run(('electron_dissociation',), n, 19., 45.)
        self.assertGreater(rate[n[1]], 0.)
        self.assertAlmostEqual(density(m, 'O_0:L005') / rate[n[1]], 1., places=12)
        self.assertAlmostEqual(density(m, 'CO') / sum(rate[k] for k in n), 1., places=12)
        self.assertAlmostEqual(m.F.sum() / 2e8, 1., places=12)
        a = 'CO2:e-attach'
        m, rate = self.electron_run(('dissociative_attachment',), [a], 4.0, 9.9)
        self.assertGreater(rate[a], 0.)
        self.assertAlmostEqual(density(m, 'CO') / rate[a], 1., places=12)
        self.assertAlmostEqual(density(m, 'O-') / rate[a], 1., places=12)
        self.assertAlmostEqual(2e8-m.F.sum(), rate[a], delta=8*np.spacing(2e8))

    def test_vuv_reactions_use_the_same_cross_sections_as_detector(self):
        c = preset('twin_cylinder_CO2_VUV')
        c['chamber']['diagnostics']['optics'].update(instrument_fwhm_nm=0., exposure_s=0., wire_stray_fraction=0.)
        c['particle_boundary']['walls']['side'].pop('recombination')
        m = MixtureSlab(c, CONFIG)
        m.solve()
        snap = m.snapshots[-1]
        self.check_balance(m, snap)
        self.assertLess(max(s['reaction_photon_residual'] for s in m.snapshots), 1e-8)
        for target in ('CO','O','CO2+'):
            self.assertGreater(density(m, target), 0.)
        self.assertAlmostEqual(density(m, 'CO') / density(m, 'O'), 1., places=5)
        with tempfile.TemporaryDirectory() as tmp:
            q = m.export(Path(tmp))
            for k in ('nuclei', 'charge', 'energy', 'kinetic', 'reaction_photon', 'twin_radiation'):
                self.assertEqual(q[k+'_status'], 'passed', k)
            with (Path(tmp)/'twin'/'optics.csv').open(encoding='utf-8-sig',newline='') as stream:
                rows = list(csv.DictReader(stream, delimiter=';'))
            selected = [row for row in rows if float(row['time_s']) == 0. and 79.95 <= float(row['wavelength_nm']) <= 80.05]
            self.assertTrue(selected)
            self.assertTrue(any(float(row['transmission']) < 0.999999 for row in selected))

    def test_surface_two_atoms_one_molecule_and_heat(self):
        c = isolated(preset(), {'O': 5.e10})
        c['radiation']['enabled'] = False
        c['particle_boundary']['walls']['side']['recombination'] = {'O': {'product': 'O2', 'probability': .25}}
        c['particle_boundary']['walls']['left']['recombination'] = {'O': {'product': 'O2', 'probability': .10}}
        m = MixtureSlab(c, CONFIG)
        m.walls.apply(1e-6)
        a, b = (m.data.resolve(name) for name in ('O','O2'))
        self.assertGreater(m.walls.heat[2], 0.)
        self.assertGreater(m.walls.heat[0], 0.)
        self.assertGreater(density(m, 'O2'), 0.)
        self.assertAlmostEqual(density(m, 'O2') * m.dz / m.walls.counts[:,b,6].sum(), 1., places=11)
        self.assertAlmostEqual(m.walls.counts[:,a,5].sum() / m.walls.counts[:,b,6].sum(), 2., places=12)
        self.assertEqual(float(m.walls.retained.sum()), 0.)
        self.check_balance(m, m.snapshot(0.))
        self.assertLess(abs(m.walls.momentum_error), 1e-10 * m.walls.momentum_scale)

    def test_dissociative_recombination_consumes_the_electron(self):
        c = isolated(preset(), {'CO2+': 2.e8}, 'dissociative_recombination')
        c['radiation']['enabled'] = False
        c['electron_initial']['Te_eV'] = .04
        m = MixtureSlab(c, CONFIG)
        m.solve()
        self.assertGreater(density(m, 'CO'), 0.)
        self.assertAlmostEqual(density(m, 'CO') / density(m, 'O'), 1., places=5)
        self.assertAlmostEqual(float(m.F.sum()) / density(m, 'CO2+'), 1., places=12)
        self.check_balance(m, m.snapshots[-1])
        h, e = kinetic_residuals(m)
        self.assertLess(max(float(abs(h).max()),float(abs(e).max())), 1e-6 * m.initial.sum())

    def test_cross_element_channels_share_the_existing_mixture(self):
        c = isolated(preset(), {'CO2': 1e10, 'H': 1e10, 'O+': 1e7, 'HeI_2_3S': 1e7, 'Li': 1e8},
                     'charge_exchange','penning','spontaneous')
        c['radiation']['enabled'] = False
        m = MixtureSlab(c, CONFIG)
        self.assertEqual(set(m.data.elements), {'H','He','Li','C','O'})
        rates = m.chemistry.event_rates(0)
        for ident in ('O+:H:CT','He*:Penning:CO2'):
            k = next(k for k,r in enumerate(m.channels) if r['id'] == ident)
            self.assertGreater(rates[k], 0.)

    def test_alkali_co2_association_needs_helium_and_returns_it(self):
        components = {'Li+': 1e8, 'Na+': 2e8, 'CO2': 2e11, 'He': 1e16}
        c = isolated(preset('twin_cylinder_C_O_partners'), components, 'three_body_association')
        m = MixtureSlab(c, CONFIG)
        reactions = {r['id']: r for r in m.chemistry.reactions}
        expected_ids = {'SF73:Li+:CO2:He': 'LiCO2+', 'CP97:Na+:CO2:He': 'NaCO2+'}
        rates = {}
        for ident in expected_ids:
            r = reactions[ident]
            rate, moments = m.chemistry.association_rate(r, 0)
            coefficient = rate_fit(r['fits'], 295., coefficient_key='alpha_cm6_s')
            expected = coefficient * np.prod([row['ne_cm3'] for row in moments.values()])
            self.assertGreater(rate, 0.)
            self.assertAlmostEqual(rate / expected, 1., places=10)
            rates[ident] = rate
        helium = m.data.resolve('He')
        initial = m.P[0, helium].copy()
        m.P[0, helium] = 0.
        for ident in rates:
            self.assertEqual(m.chemistry.association_rate(reactions[ident], 0)[0], 0.)
        m.P[0, helium] = initial
        dt = 1e-5
        counts = m.chemistry.evolve(0, dt)
        for ident, product in expected_ids.items():
            self.assertAlmostEqual(counts[reactions[ident]['channel']] / (rates[ident] * dt), 1., places=11)
            self.assertAlmostEqual(density(m, product) / (rates[ident] * dt), 1., places=11)
        self.assertAlmostEqual(density(m, 'He') / initial.sum(), 1., places=13)
        self.check_balance(m, m.snapshot(dt))

    def test_cold_inverse_charge_exchange_has_bounded_phase_loss(self):
        c = isolated(preset('twin_cylinder_C_O_partners'), {'Li+': 1e8, 'H': 1e10}, 'charge_exchange')
        m = MixtureSlab(c, CONFIG)
        reaction = next(r for r in m.chemistry.reactions if r['id'] == 'GP98:H_Liplus:inverse_CT')
        kernel = m.chemistry.kernel(reaction, 0)
        self.assertGreater(float(kernel.max()), 0.)
        self.assertLess(float(kernel.max()), 1e-18)
        self.assertTrue(m.chemistry.domain_audit[reaction['id']]['phase_tail_limited'])
        m.solve()
        self.assertEqual(m.rejected, 0)
        self.check_balance(m, m.snapshots[-1])

    def test_numpy_and_reference_kinematics_agree(self):
        cfg = dict(energy_min_eV=1e-3, energy_max_eV=60., energy_points=16, angular_points=4)
        a = PhaseGrid(cfg)
        b = PhaseGrid(cfg, 4e-23)
        rng = np.random.default_rng(65)
        f = np.zeros(np.prod(a.shape))
        g = np.zeros(np.prod(b.shape))
        f[24:26] = rng.random(2)
        f[36:40] = rng.random(4)
        g[7:12] = rng.random(5)
        rel_phi = np.array([.5, 2.7])
        k = rng.random((len(f), len(g), len(rel_phi)))
        angle, w = np.polynomial.legendre.leggauss(2)
        phi = np.array([.1, 1.3, 4.2])
        for grids in ((b,a),(b,b,a),(b,b,a,a),(b,b,b,a,a)):
            # Exercise an endothermic channel as well as the kinematic
            # energy that must be shared among all outgoing particles.
            args=(f,g,a.mass,b.mass,a.vz.ravel(),a.vperp.ravel(),b.vz.ravel(),b.vperp.ravel(),rel_phi,k,
                  .7,1.,-.2,np.array([q.mass for q in grids]),
                  TypedList([q.e for q in grids]),TypedList([q.mu for q in grids]),angle,w/2.,phi,-1.)
            old = products(*args)
            new = products_numpy(*args)
            for x, y in zip(old, new):
                np.testing.assert_allclose(x, y, rtol=1e-11, atol=1e-13)


if __name__ == '__main__':
    unittest.main()
