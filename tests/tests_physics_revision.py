"""Short offline regression checks. Distinct from the workbench CSV drivers."""
import unittest
import numpy as np
from scipy.integrate import quad
from particle_kinetics import PhaseGrid, ME, EV, stream_open
from tests_mixture import build, config


class Regression(unittest.TestCase):
    def test_vacuum_both_directions_nonuniform_time_steps(self):
        n = 37
        velocity = np.array([[-2.2, 0., 1.7]])
        zero = np.zeros_like(velocity)
        f = np.zeros((n, 1, 3))
        f[7:18] = 3.
        out = 0.
        elapsed = 0.
        for dt in [.025, .04, .002, .015, .034, .13, .2, .4]:
            f, flux = stream_open(f, velocity, dt, 1/n, zero, zero)
            out += flux
            elapsed += dt
            edges = np.arange(n+1)[:,None,None]-velocity*elapsed*n
            exact = 3*np.diff(np.clip(edges, 7, 18), axis=0)
            np.testing.assert_allclose(f, exact, atol=1e-12)
            np.testing.assert_allclose(f.sum(axis=0)/n+out, 33/n, atol=1e-12)
            self.assertGreaterEqual(f.min(), 0.)

    def test_vacuum_inplace_update_breaks_continuation(self):
        v = np.ones((1,1))
        z = np.zeros_like(v)
        f, _ = stream_open(np.ones((8,1,1)),v,.4,1,z,z)
        f.fill(0.)
        f[2] = 2.
        out, _ = stream_open(f,v,.25,1,z,z)
        np.testing.assert_allclose(out.ravel(), [0.,0.,1.5,.5,0.,0.,0.,0.])

    def test_zero_field_empty_and_disabled(self):
        c = config()
        c.update(initial_cm3={}, electron_initial=dict(density_cm3=0.))
        for options in [[], [dict(enabled=False,mode='electrons')],
                        [dict(mode='electrons',id='off',rate_cm2_s=0.)]]:
            c['spatial_sources'] = options
            with self.assertRaisesRegex(ValueError,'непустая'):
                build(c)

    def test_thermal_free_flight_moments_and_continuum(self):
        for mass in (ME,1.67e-24):
            g = PhaseGrid(dict(energy_min_eV=1.e-4,energy_max_eV=30.,
                               energy_points=16,angular_points=4), mass)
            for temp in (.75,1.,1.35):
                f = g.initial(dict(Te_eV=temp),1.)
                self.assertAlmostEqual(float(np.sum(f*g.e[:,None])),1.5*temp,places=9)
                self.assertAlmostEqual(float(np.sum(f*g.vz**2))*mass/EV,temp,places=9)
                for tau in (.25, .48, .67, 1., 2.):
                    ref = quad(lambda x: (1-tau*x)*np.exp(-.5*x*x)*np.sqrt(2/np.pi),0,1/tau)[0]
                    got = np.sum(f*np.maximum(0.,1-tau*abs(g.vz)/np.sqrt(temp*EV/mass)))
                    self.assertLess(abs(got-ref),.01,(mass,temp,tau,got,ref))

    def test_cold_kicks_count_energy_and_momentum(self):
        for sign in (-1,1):
            for mass in (ME, 1.67e-24):
                g = PhaseGrid(dict(energy_min_eV=.005,energy_max_eV=50.,
                                   energy_points=32,angular_points=8),mass)
                f = np.zeros(g.shape)
                f[17,0 if sign<0 else -1] = 3.
                speed = sign*(.7*g.v[17]+.3*g.v[18])
                out,err,dp = g.kick(f,speed-sign*g.v[17])
                self.assertAlmostEqual(float(out.sum()),3.)
                self.assertAlmostEqual(float((out*g.vz).sum())/(3*speed),1.,places=12)
                self.assertAlmostEqual(float((out*g.e[:,None]).sum())*2*EV/(3*mass*speed**2),1.,places=12)
                self.assertGreaterEqual(out.min(),0.)

    def test_weak_channel_and_reversed_impulse(self):
        for sign in (-1,1):
            c = config()
            c.update(initial_cm3={'H':1.e10},level_selection={'mode':'auto','missing_data':'report'})
            c['electron_initial'].update(density_cm3=1000.,angular_bias=.8*sign)
            c['processes']['electron_bound_bound'] = True
            c['solver'].update(t_end_s=1.e-7,max_step_s=2.e-8)
            m = build(c, upper=True)
            self.assertTrue(m.selection.active[m.index['Hup']])
            def moment():
                e = ME*np.sum(m.F*m.ge.vz)
                h = sum(m.gh[s['element']].mass*np.sum(m.P[:,j]*m.gh[s['element']].vz)
                        for j,s in enumerate(m.states))
                return e,h
            e0,h0 = moment()
            m.solve()
            e,h = moment()
            self.assertLess(abs((e-e0)+(h-h0))/abs(e0),1e-6)
            self.assertGreater(sign*(h-h0),0.)
            self.assertGreater(m.integral.sum(),0.)

    def test_binary_conservation_both_cache_paths(self):
        for cache in [0,256]:
            c = config()
            c['collisions'].update(ei_binary=True)
            c['performance']['collision_cache_mb'] = cache
            c['initial_cm3'] = {'H+':1.e7}
            m = build(c)
            g = m.gh['H']
            def pair():
                return (ME*np.sum(m.ge.vz*m.F)+g.mass*np.sum(g.vz*m.P),
                        np.sum(m.ge.e[:,None]*m.F)+np.sum(g.e[:,None]*m.P))
            before = np.array(pair())
            m._binary(0,1e-7)
            np.testing.assert_allclose(pair(),before,rtol=1e-6,atol=0.)
            self.assertGreaterEqual(min(m.F.min(),m.P.min()),0.)


if __name__ == '__main__':
    unittest.main(verbosity=2)
