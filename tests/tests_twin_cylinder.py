"""Regression cases for cylinder geometry, surface conservation and readout."""
from copy import deepcopy
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.constants import Stefan_Boltzmann

from cylinder import Cylinder, planck_radiance, prepare_cylinder
from mixture_kinetics import MixtureSlab
from twin_optics import causal_average
from twin_scan import design_grid


ROOT = Path(__file__).resolve().parents[1] / 'configs'


def preset():
    return json.loads((ROOT / 'twin_cylinder.json').read_text(encoding='utf-8'))


def chamber_only():
    cfg = preset()
    cfg['chamber'].pop('collector')
    cfg['chamber'].pop('filament')
    cfg['chamber'].pop('feeds', None)
    cfg['chamber']['diagnostics'] = {'plots': False}
    cfg['chamber']['pump_speed_L_s'] = 0.
    cfg['chamber']['wall_access'] = {'neutral': 1., 'ion': 1., 'electron': 0.}
    cfg['cells'] = 1
    return cfg


class CylinderTests(unittest.TestCase):
    def test_fixed_volume_design_and_radial_chord(self):
        geometries = list(design_grid({'volume_cm3': [100.], 'length_to_diameter': [1., 3.]}))
        self.assertEqual(len(geometries), 2)
        for g, ratio in zip(geometries, [1., 3.]):
            self.assertAlmostEqual(g.volume_cm3, 100.)
            self.assertAlmostEqual(g.length_cm / g.diameter_cm, ratio)
        self.assertAlmostEqual(Cylinder(8., 10.).chord_cm(3.), 8.)

    def test_planck_power_and_filament_log_conserve_source_scale(self):
        wavelength = np.geomspace(50, 1e6, 6000)
        np.testing.assert_allclose(np.pi * np.trapezoid(planck_radiance(wavelength, 1700.), wavelength),
                                   Stefan_Boltzmann * 1700.**4 / 1e4, rtol=1e-5)
        cfg = preset()
        stop = cfg['solver']['t_end_s']
        with TemporaryDirectory() as folder:
            path = Path(folder) / 'filament.csv'
            path.write_text(f'time_s,temperature_K\n0,1600\n{stop/2},1800\n{stop},2000\n', encoding='utf-8')
            cfg['chamber']['filament'].pop('temperature_K')
            cfg['chamber']['filament']['temperature_csv'] = str(path)
            cfg['chamber']['filament']['thermionic'] = {
                'work_function_eV': 4.2, 'richardson_A_cm2_K2': 40., 'collection_fraction': .8}
            left, g1, wire1 = prepare_cylinder(cfg, ROOT)
            cfg['chamber']['diameter_cm'] *= 2
            right, g2, wire2 = prepare_cylinder(cfg, ROOT)
        self.assertEqual(len(wire1.segments), 2)
        self.assertLess(wire1.segments[0]['electron_current_A'], wire1.segments[1]['electron_current_A'])
        self.assertEqual(wire2.at(stop / 2)['temperature_K'], 1800.)
        for mode, field in [('electrons', 'rate_cm2_s'), ('radiation', 'multiplier_W_cm2')]:
            a = next(row for row in left['spatial_sources'] if row['mode'] == mode)
            b = next(row for row in right['spatial_sources'] if row['mode'] == mode)
            self.assertAlmostEqual(a[field] / b[field], g2.section_cm2 / g1.section_cm2)

    def test_radial_quench_and_charge_match_phase_space_events(self):
        model = MixtureSlab(chamber_only(), ROOT)
        m = model
        before_n, before_q, before_u = m.totals(), m.total_charge(), m.total_energy()
        metastable = m.data.resolve('HeI_2_3S')
        dt = 8e-7
        initial = m.P[:, metastable].copy()
        expected = initial * np.exp(-dt * m.walls.side_rates[metastable] * .8)
        m.walls._side_and_pump(dt)
        np.testing.assert_allclose(m.P[:, metastable], expected, rtol=1e-14)
        count = float((initial - expected).sum()) * m.dz
        self.assertAlmostEqual(m.walls.counts[2, metastable, 1] / count, 1., places=12)
        np.testing.assert_allclose(m.totals(), before_n, rtol=5e-15)
        self.assertAlmostEqual((m.total_charge() + m.walls.charge.sum() - before_q) / 1e9, 0., places=13)
        self.assertAlmostEqual((m.total_energy() + m.walls.heat.sum()) / before_u, 1., places=13)

    def test_molecular_neutral_return_and_retained_nuclei(self):
        cfg = chamber_only()
        cfg['gas']['components'] = [
            {'species': 'H2', 'density_cm3': 1e9}, {'species': 'H2+', 'density_cm3': 1e7},
            {'species': 'H3+', 'density_cm3': 1e7}]
        cfg['level_selection']['forced_levels'] = []
        cfg['particle_boundary']['walls']['side'].pop('overrides')
        cfg['chemistry'] = {'enabled': True, 'directory': '../data/reactions',
                            'components_directory': '../data/components'}
        m = MixtureSlab(cfg, ROOT)
        molecular_ion, neutral, unavailable = [m.data.resolve(name) for name in ('H2+', 'H2', 'H3+')]
        old_n = m.totals()
        old_charge = m.total_charge()
        old_energy = m.total_energy()
        neutral_before = float(m.n[:, neutral].sum())
        m.walls._side_and_pump(1e-6)
        self.assertEqual(m.walls.rules[2][molecular_ion].target, neutral)
        self.assertGreater(m.n[:, neutral].sum(), neutral_before)
        self.assertGreater(m.walls.retained[2, unavailable], 0.)
        self.assertEqual(m.walls.retained[2, molecular_ion], 0.)
        np.testing.assert_allclose(m.totals() + m.walls.retained.sum(axis=0) @ m.nuclear_counts, old_n, rtol=5e-15)
        self.assertAlmostEqual((m.total_charge() + m.walls.charge.sum() - old_charge) / 1e9, 0., places=13)
        self.assertAlmostEqual((m.total_energy() + m.walls.heat.sum()) / old_energy, 1., places=13)

    def test_neutral_pumping_and_external_energy(self):
        cfg = chamber_only()
        cfg['chamber']['wall_access'] = {'neutral': 0., 'ion': 0., 'electron': 0.}
        cfg['chamber']['pump_speed_L_s'] = 25000.
        m = MixtureSlab(cfg, ROOT)
        dt = 2e-6
        n = m.n.copy()
        energy = m.total_energy()
        m.walls._side_and_pump(dt)
        expected = np.where(m.charges == 0, np.exp(-m.walls.pump_frequency * dt), 1.)
        np.testing.assert_allclose(m.n, n * expected, rtol=1e-14)
        np.testing.assert_allclose(m.walls.retained[3], ((1 - expected) * n * m.dz).sum(axis=0), rtol=1e-14)
        self.assertAlmostEqual((m.total_energy() + m.walls.heat[3]) / energy, 1., places=13)

    def test_instrument_exposure_and_full_demo(self):
        np.testing.assert_allclose(causal_average(np.array([0., 1., 2.]), np.array([0., 1., 2.]), .5),
                                   [0., .75, 1.75])
        cfg = deepcopy(preset())
        cfg['chamber']['diagnostics']['plots'] = False
        with TemporaryDirectory() as temp:
            out = Path(temp)
            log = out / 'measurement.csv'
            log.write_text('time_s,signal,value,sigma,wavelength_nm\n'
                           '0,collector:cup:current_A,0,1e-6,\n'
                           '0,optics:transmission,1,0.001,1083.31377\n', encoding='utf-8')
            cfg['chamber']['diagnostics']['measurements_csv'] = str(log)
            m = MixtureSlab(cfg, ROOT)
            m.solve()
            result = m.twin.evaluate()
            status = m.export(out)
            self.assertTrue(all(x != 'failed' for k, x in status.items() if k.endswith('_status')))
            self.assertGreater(float(result['emission'].max()), 0.)
            self.assertLess(float(result['transmission'].min()), 1.)
            self.assertTrue(np.all(result['mass'] > 0))
            self.assertTrue(np.all(result['gas'] > 0))
            collector = result['collector']
            self.assertNotEqual(collector['charge_C'][-1], 0.)
            np.testing.assert_allclose(collector['current'].sum(axis=1), collector['net_current_A'], rtol=1e-12, atol=1e-20)
            self.assertAlmostEqual(np.sum(collector['net_current_A'][1:] * np.diff(result['times'])) / collector['charge_C'][-1], 1.)
            with (out / 'twin' / 'measurement_comparison.csv').open(encoding='utf-8-sig', newline='') as file:
                rows = list(csv.DictReader(file, delimiter=';'))
            self.assertEqual([r['status'] for r in rows], ['compared', 'compared'])
            self.assertLess(float(rows[1]['predicted']), 1.)
