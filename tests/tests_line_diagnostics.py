"""Independent moment, Einstein-intensity, Doppler and diagnostic tests."""
from copy import deepcopy
import csv
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from line_diagnostics import kinetic_moments,temperatures,mean_temperature,LineDiagnostics,KB,EV,AMU,C,H
from mixture_kinetics import MixtureSlab,ROOT
from atomic_database import HC_EV_CM
from result_store import ResultData,FILE_STORE
from result_plots import PlotOptions,build_plots,save_pages
from tests_mixture import config,synthetic_bank


def make_result(folder):
    cfg=config();cfg['initial_cm3'].update(Hup=2e5,Heup=1e4);cfg['processes']['spontaneous']=True
    cfg['solver'].update(t_end_s=1e-8,max_step_s=1e-9,min_step_s=1e-18)
    bank,photo=synthetic_bank(upper=True)
    state=dict(bank.states[2],id='Heup',label='SYNTHETIC He upper',n=2,L=1,g=3,multiplicity=1,is_ground=False,energy_cm1=1.2/HC_EV_CM,excitation_eV=1.2)
    bank.index['Heup']=len(bank.states);bank.parent_index[len(bank.states)]=3;bank.states.append(state);bank.by['Heup']=state
    bank.lines=[dict(id='SYNTHETIC:H',lower='H0',upper='Hup',A_s=1e7,pump=True,source='SYNTHETIC operator test'),
                dict(id='SYNTHETIC:He',lower='He0',upper='Heup',A_s=2e7,pump=True,source='SYNTHETIC operator test')]
    with patch('mixture_kinetics.MixtureData',return_value=bank),patch('mixture_kinetics.PhotoBank',return_value=photo):m=MixtureSlab(cfg,ROOT)
    m.solve();m.export(folder);return m,ResultData(folder)


class TemperatureMoments(unittest.TestCase):
    def test_two_beams_have_the_analytic_central_temperature(self):
        speed=2e5;mass=4*AMU;e=np.array([mass*speed**2/(2*EV)]);vz=np.array([[-speed,speed]])
        moments=kinetic_moments(np.array([[[[1.,3.]]]]),e,vz,mass)
        self.assertAlmostEqual(float(moments['velocity'][0,0]),speed/2)
        self.assertAlmostEqual(float(moments['parallel'][0,0]),mass*.75*speed**2/KB,places=8)
        self.assertAlmostEqual(float(moments['perpendicular'][0,0]),0.,places=10)
        self.assertAlmostEqual(float(moments['mean'][0,0]),mass*.25*speed**2/KB,places=8)

    def test_pure_drift_is_not_a_temperature_and_empty_species_is_undefined(self):
        speed=1e6;mass=AMU;e=np.array([mass*speed**2/(2*EV)]);vz=np.array([[speed]])
        m=kinetic_moments(np.array([[[[1.]],[[0.]]]]),e,vz,mass)
        self.assertEqual(m['mean'][0,0],0.);self.assertTrue(np.isnan(m['mean'][0,1]))

    def test_layer_mean_is_density_weighted_without_shear_heating(self):
        m={'mean':np.array([[100.,900.]]),'density':np.array([[1.,9.]])}
        self.assertEqual(float(mean_temperature(m)[0]),820.)


class DiagnosticLines(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.folder=Path(self.temp.name)
        self.model,self.data=make_result(self.folder);self.lines=LineDiagnostics(self.data)

    def test_two_elements_are_available_and_ranked_by_populations_not_A_alone(self):
        self.assertEqual({line['species'] for line in self.lines.lines},{'H0','He0'})
        self.assertEqual(self.lines.ranked(count=1),['A:SYNTHETIC:H'])
        self.assertEqual(self.lines.ranked('absorption',count=1),['A:SYNTHETIC:H'])
        self.assertEqual(self.lines.ranked(wavelength_max=1100.),['A:SYNTHETIC:He'])

    def test_line_integral_equals_independent_Einstein_radiance(self):
        line=self.lines.by_id['A:SYNTHETIC:H'];profile=self.lines.profile(line['id'],time_index=0)
        density=self.data['n_cm3'][0,0,self.lines.indices[line['upper']]]
        expected=density*line['A_s']*H*line['nu_Hz']/(4*np.pi)*1e-7*self.lines.dx
        actual=np.trapezoid(profile['emission_W_cm2_sr_nm'],profile['wavelength_nm'])
        self.assertAlmostEqual(float(actual/expected),1.,places=7)

    def test_absorption_integral_matches_independent_oscillator_strength_limit(self):
        line=self.lines.by_id['A:SYNTHETIC:H'];profile=self.lines.profile(line['id'],time_index=0)
        wave=profile['wavelength_nm'];thin=float(np.trapezoid(profile['tau'],wave))
        expected=self.lines.series(line,'absorption',cell=0)[0]
        self.assertAlmostEqual(thin/expected,1.,places=7)

    def test_integrated_intensity_for_column_cell_distance_and_csv(self):
        ident='A:SYNTHETIC:H'
        length=self.lines.dx
        self.data.arrays['position_cm']=length*np.array([.25,.75])
        population=self.data['n_cm3']
        self.data.arrays['n_cm3']=np.concatenate((population,3*population),axis=1)
        diagnostics=LineDiagnostics(self.data)
        line=diagnostics.by_id[ident]
        upper=population[:,0,diagnostics.indices[line['upper']]]
        per_cell=upper*line['A_s']*H*line['nu_Hz']*1e-7*length/(8*np.pi)

        options=dict(metrics=['line_intensity'],line_ids=[ident])
        column=build_plots(self.data,PlotOptions(**options))[0]
        cell=build_plots(self.data,PlotOptions(cell=1,**options))[0]
        space=build_plots(self.data,PlotOptions(axis='space',time_index=0,**options))[0]
        np.testing.assert_allclose(column.curves[0][1],4*per_cell,rtol=1e-14)
        np.testing.assert_allclose(cell.curves[0][1],3*per_cell,rtol=1e-14)
        np.testing.assert_allclose(space.x,[0.,length/2,length])
        np.testing.assert_allclose(space.curves[0][1],[0.,per_cell[0],4*per_cell[0]],rtol=1e-14)
        self.assertIn('весь слой',column.title)
        self.assertIn('Вт см⁻² ср⁻¹',column.figure.axes[0].get_ylabel())

        plot,=save_pages([space],self.folder/'intensity',export_csv=True)
        with plot.with_suffix('.csv').open(encoding='utf-8-sig',newline='') as handle:
            header,*rows=csv.reader(handle,delimiter=';')
        self.assertEqual(header[0],'Расстояние, см')
        self.assertIn('Вт см⁻² ср⁻¹',header[1])
        np.testing.assert_allclose(np.array(rows,dtype=float)[:,1],space.curves[0][1])

    def test_upper_population_gives_gain_instead_of_positive_absorption(self):
        j=self.lines.indices['H0'];self.data['n_cm3'][:,:,j]=0.;self.data['heavy_cm3'][:,:,j]=0.
        profile=self.lines.profile('A:SYNTHETIC:H');self.assertLess(profile['absorption_percent'].min(),0.)
        self.assertLessEqual(profile['tau'].max(),0.)

    def test_temperatures_match_existing_phase_grid_energy_moment(self):
        m=self.model;expected=m.ge.moments(m.snapshots[0]['F'][0])['T_moment_eV']
        self.assertAlmostEqual(temperatures(self.data)['mean'][0,0]*KB/EV,expected,places=12)

    def test_disabled_spontaneous_channel_has_no_diagnostic_emission(self):
        self.data.reactions=[r for r in self.data.reactions if r['id']!='A:SYNTHETIC:H'];diag=LineDiagnostics(self.data)
        self.assertEqual(diag.values('A:SYNTHETIC:H').max(),0.)
        self.assertEqual(diag.series('A:SYNTHETIC:H','intensity').max(),0.)
        self.assertEqual(diag.profile('A:SYNTHETIC:H')['emission_W_cm2_sr_nm'].max(),0.)

    def test_all_new_plots_work_on_old_store_without_changing_physics_or_npz(self):
        self.data.meta['version']='2.8.2';before=hashlib.sha256((self.folder/FILE_STORE).read_bytes()).hexdigest();phase=self.model.P.copy()
        pages=build_plots(self.data,PlotOptions(metrics=['line_emission','line_absorption','line_emission_profile','line_absorption_profile','temperature_e','temperature_heavy'],line_count=1))
        self.assertEqual(len(pages),6);self.assertTrue(all(page.figure.axes[0].get_legend() is None or page.figure.legends for page in pages))
        np.testing.assert_array_equal(self.model.P,phase);self.assertEqual(hashlib.sha256((self.folder/FILE_STORE).read_bytes()).hexdigest(),before)
        saved=save_pages(pages,self.folder/'chosen',True);self.assertEqual(len(saved),6)

    def test_temperature_space_and_eV_options_use_saved_local_values(self):
        page=build_plots(self.data,PlotOptions(metrics=['temperature_e'],axis='space',temperature_unit='eV',temperature_component='parallel'))[0]
        np.testing.assert_allclose(page.curves[0][1],temperatures(self.data)['parallel'][-1]*KB/EV)
        self.assertEqual(page.figure.axes[0].get_xlabel(),'Расстояние, см')

    def test_narrow_profiles_show_absolute_wavelengths_and_unclipped_title(self):
        page=build_plots(self.data,PlotOptions(metrics=['line_emission_profile'],line_count=1))[0];ax=page.figure.axes[0]
        self.assertFalse(ax.xaxis.get_major_formatter().get_useOffset());page.figure.canvas.draw()
        self.assertLessEqual(ax.title.get_window_extent().y1,page.figure.bbox.y1)


if __name__=='__main__':unittest.main()
