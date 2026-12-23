"""Independent microsecond verification with prepared real H/He data.

Physical validity remains limited by the cross-section catalogue and the
operator-splitting scheme. These are verification tests, not experimental V&V.
"""
import unittest
import numpy as np
from particle_kinetics import PhaseGrid
from experiments.microsecond_suite import run_case,settings,evaluate,END
from mixture_kinetics import MixtureSlab,ROOT

class MicrosecondPhysics(unittest.TestCase):
    def test_zero_weight_hot_electron_tail_does_not_require_5ev_grid(self):
        g=PhaseGrid(dict(energy_min_eV=1e-5,energy_max_eV=10.,energy_points=32,angular_points=4))
        cold=g.initial(dict(Te_eV=.2,hot_fraction=0.),1e7)
        self.assertAlmostEqual(cold.sum()/1e7,1.,places=12)
        hot=g.initial(dict(Te_eV=.2,hot_fraction=1.,hot_Te_eV=.6),1e7)
        self.assertAlmostEqual(hot.sum()/1e7,1.,places=12)

    def test_actual_atomic_and_chemistry_stoichiometry(self):
        cfg=settings('dark',.5,300);cfg['chemistry']['enabled']=True
        m=MixtureSlab(cfg,ROOT/'configs')
        S=m.network.matrix
        self.assertGreater(len(m.chemistry.reactions),0)
        self.assertEqual(np.max(np.abs(m.nuclear_counts.T@S[:m.ns])),0)
        self.assertEqual(np.max(np.abs(m.charges@S[:m.ns]-S[m.ns])),0)

    def test_light_changes_upper_level_and_switches_on_exact_boundaries(self):
        dark,_,_=run_case('dark',.5,300)
        illuminated,metrics,_=run_case('light_early',.5,300)
        self.assertGreater(metrics['final_He2_3P_cm3'],50*float(dark.n[:,next(j for j,r in enumerate(dark.states) if r['id']=='He_0:L004')].mean()))
        times=[s['time_s'] for s in illuminated.snapshots]
        self.assertIn(1e-7,times);self.assertIn(4e-7,times)
        self.assertLess(metrics['max_nuclear_residual_rel'],1e-10)
        self.assertLess(metrics['max_charge_residual_rel'],1e-10)
        self.assertLess(metrics['max_energy_residual_rel'],1e-6)

    def test_exact_pulses_and_stoichiometric_trajectory(self):
        m,r,_=run_case('staggered',.8,300)
        self.assertEqual(m.end,END)
        self.assertEqual(r['stoich_nuclei_bad'],0)
        self.assertEqual(r['stoich_charge_bad'],0)
        self.assertLess(r['max_nuclear_residual_rel'],1e-10)
        self.assertLess(r['max_charge_residual_rel'],1e-10)
        self.assertLess(r['max_stoich_trajectory_residual_rel'],1e-10)
        self.assertLess(r['max_electron_trajectory_residual_rel'],1e-10)
        self.assertLess(r['max_energy_residual_rel'],1e-6)
        self.assertLess(r['max_pulse_dose_abs_cm2']/max(1,r['source_column_cm2']),1e-12)
        self.assertGreaterEqual(r['minimum_phase_value'],0)

    def test_temperature_and_pulse_order_change_kinetics(self):
        a,lo,_=run_case('light_early',.5,300)
        b,late,_=run_case('light_late',.5,300)
        c,hot,_=run_case('overlap',6.,10000)
        self.assertGreater(late['final_He2_3P_cm3'],lo['final_He2_3P_cm3'])
        self.assertNotAlmostEqual(hot['final_He2_3P_cm3'],lo['final_He2_3P_cm3'])
        self.assertTrue(all(row['max_nuclear_residual_rel']<1e-10 for row in [lo,late,hot]))

    def test_exact_piecewise_two_level_kinetics(self):
        # Analytic reference: a pulse over 0.2...0.5 microseconds, then decay.
        from level_selection import frozen_evolution
        total=1e9;gamma=2e6;A=1e7
        channels=[dict(i=0,j=1,kind='photoexcitation'),dict(i=1,j=0,kind='spontaneous')]
        population=np.array([[total],[0.]])
        for rates,duration in [(np.array([0.,A]),2e-7),
                               (np.array([gamma,A]),3e-7),
                               (np.array([0.,A]),5e-7)]:
            population,_=frozen_evolution(population,channels,rates,duration)
        expected=total*gamma/(gamma+A)*(-np.expm1(-(gamma+A)*3e-7))*np.exp(-A*5e-7)
        self.assertAlmostEqual(population[1,0]/expected,1.,places=11)
        self.assertAlmostEqual(population.sum()/total,1.,places=13)

    def test_bgk_pulsed_electron_balance(self):
        cfg=settings('electron_early',.8,300)
        cfg['collisions'].update(ee_bgk=True,ii_bgk=True)
        model=MixtureSlab(cfg,ROOT/'configs')
        model.solve()
        metrics=evaluate(model,'electron_early_with_bgk',.8,300)
        self.assertLess(metrics['max_nuclear_residual_rel'],1e-10)
        self.assertLess(metrics['max_charge_residual_rel'],1e-10)
        self.assertLess(metrics['max_energy_residual_rel'],1e-6)

    def test_temporal_refinement_of_he_2p(self):
        vals=[]
        for dt in (1e-7,5e-8,2.5e-8):
            _,r,_=run_case('staggered',.8,300,dt)
            vals.append(r['final_He2_3P_cm3'])
        self.assertLess(abs(vals[1]-vals[2]),abs(vals[0]-vals[1]))
        self.assertLess(abs(vals[1]-vals[2])/max(vals[2],1.),3e-5)

if __name__=='__main__':unittest.main()
