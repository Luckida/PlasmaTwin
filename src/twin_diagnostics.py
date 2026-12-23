"""Instrument responses, measured-data replay and independent cylinder budgets."""
import csv
from pathlib import Path

import numpy as np
from scipy.constants import atomic_mass, elementary_charge

from atomic_database import write_csv, write_json
from cylinder import keys, number, positive
from line_diagnostics import KB, kinetic_moments
from twin_optics import TwinOptics, causal_average


def instrument_response(times, values, tau):
    """First-order instrument response to a piecewise-linear input."""
    values = np.asarray(values, dtype=float)
    if tau == 0.:
        return values
    result = values.copy()
    for j, dt in enumerate(np.diff(times), start=1):
        if not np.all(np.isfinite([result[j - 1], values[j - 1], values[j]])):
            continue
        q = dt / tau
        if q == 0.:
            result[j] = result[j - 1]
            continue
        a = -np.expm1(-q)
        ramp = .5 * q if q < 1e-6 else 1 - a / q
        result[j] = result[j - 1] + a * (values[j - 1] - result[j - 1]) + ramp * (values[j] - values[j - 1])
    return result


def interval_rate(times, cumulative):
    shape = (-1,) + (1,) * (cumulative.ndim - 1)
    return np.concatenate([np.zeros_like(cumulative[:1]),
                           np.diff(cumulative, axis=0) / np.diff(times).reshape(shape)])


class TwinDiagnostics:
    def __init__(self, model):
        self.model = model
        cfg = model.cfg['chamber'].get('diagnostics', {})
        keys(cfg, ('optics', 'mass', 'temperature_response_s', 'temperature_position_fraction',
                   'measurements_csv', 'plots'),
             'chamber.diagnostics')
        self.optics = TwinOptics(model, cfg.get('optics', {}))
        self.mass_channels = self._mass_channels(cfg.get('mass', {}))
        self.thermal_tau = number(cfg.get('temperature_response_s', 0.), 'temperature_response_s')
        self.temperature_slice = slice(None)
        if 'temperature_position_fraction' in cfg:
            position = number(cfg['temperature_position_fraction'], 'temperature_position_fraction', 0., 1.)
            cell = min(int(position * model.cells), model.cells - 1)
            self.temperature_slice = slice(cell, cell + 1)
        self.walls_K = self._wall_temperatures(model.cfg['chamber'].get('wall_temperature_K', model.Tn))
        self.measurements = self._load_measurements(model.root / cfg['measurements_csv']) if 'measurements_csv' in cfg else []
        self.plots = cfg.get('plots', True)
        if type(self.plots) is not bool:
            raise ValueError('diagnostics.plots: true или false.')

    def _wall_temperatures(self, temperatures):
        if not isinstance(temperatures, dict):
            return {name: positive(temperatures, 'wall_temperature_K') for name in ('left', 'right', 'side')}
        keys(temperatures, ('left', 'right', 'side'), 'wall_temperature_K')
        return {name: positive(temperatures.get(name, self.model.Tn), 'wall_temperature_K.' + name)
                for name in ('left', 'right', 'side')}

    def _mass_channels(self, cfg):
        keys(cfg, ('position_fraction', 'aperture_cm2', 'response_s', 'channels'), 'diagnostics.mass')
        position = number(cfg.get('position_fraction', .5), 'mass.position_fraction', 0., 1.)
        self.mass_cell = min(int(position * self.model.cells), self.model.cells - 1)
        self.mass_aperture = number(cfg.get('aperture_cm2', 0.), 'mass.aperture_cm2', 0.,
                                    self.model.chamber.lateral_cm2 / self.model.cells)
        self.mass_tau = number(cfg.get('response_s', 0.), 'mass.response_s')
        channels = cfg.get('channels', [])
        if not isinstance(channels, list):
            raise ValueError('mass.channels: требуется список каналов.')
        out = []
        for item in channels:
            keys(item, ('id', 'mode', 'mz', 'response', 'offset_A'), 'mass channel')
            ident = item.get('id')
            if not isinstance(ident, str) or not ident or ':' in ident or any(row['id'] == ident for row in out):
                raise ValueError('Масс-спектрометр: нужен уникальный id канала без двоеточия.')
            mode = item.get('mode', 'neutral')
            if mode not in ('neutral', 'ions'):
                raise ValueError('mass channel mode: neutral или ions.')
            if mode == 'ions' and not self.mass_aperture:
                raise ValueError('Для прямого отбора ионов задайте mass.aperture_cm2.')
            response = item.get('response')
            if not isinstance(response, dict) or not response:
                raise ValueError('Масс-спектрометр: задайте матрицу отклика response.')
            weights = np.zeros(self.model.ns)
            used = set()
            for name, value in response.items():
                state = self.model.states[self.model.data.resolve(name)]
                species = state['species']
                if (mode == 'neutral') != (state['charge'] == 0):
                    raise ValueError(f'Канал {ident} и заряд компонента {name} несовместимы.')
                if species in used:
                    raise ValueError(f'Канал {ident}: повтор компонента {species}.')
                used.add(species)
                weights[[s['species'] == species for s in self.model.states]] = number(value, f'{ident}.response.{name}')
            out.append(dict(id=ident, mode=mode, mz=positive(item.get('mz'), 'mass channel mz'),
                            offset_A=number(item.get('offset_A', 0.), 'offset_A', -1e9, 1e9),
                            weights=weights))
        return out

    def _load_measurements(self, path):
        channels = set(self.base_signals())
        rows = []
        with Path(path).open(encoding='utf-8-sig', newline='') as stream:
            reader = csv.DictReader(stream)
            if not {'time_s', 'signal', 'value'} <= set(reader.fieldnames or []):
                raise ValueError('measurements_csv требует time_s,signal,value.')
            for row in reader:
                signal = row['signal'].strip()
                spectral = signal in ('optics:transmission', 'optics:emission_W_cm2_sr_nm', 'optics:total_W_cm2_sr_nm')
                if not spectral and signal not in channels:
                    raise ValueError(f'Неизвестный измеряемый сигнал {signal}.')
                wavelength = number(row.get('wavelength_nm'), 'measurement wavelength_nm',
                                    self.optics.wavelength[0], self.optics.wavelength[-1]) if spectral else None
                rows.append(dict(time_s=number(row['time_s'], 'measurement time_s', 0., self.model.end),
                                 signal=signal, wavelength_nm=wavelength,
                                 value=number(row['value'], 'measurement value', -float('inf')),
                                 sigma=positive(row['sigma'], 'measurement sigma') if row.get('sigma') else None))
        return rows

    def base_signals(self):
        values = ['pressure:gas_Pa', 'temperature:gas_K', 'temperature:electrons_K',
                  'temperature:filament_K', 'optics:emission_W_cm2_sr', 'optics:equivalent_width_nm',
                  *('temperature:wall_' + name + '_K' for name in self.walls_K),
                  *('mass:' + row['id'] + ':signal_A' for row in self.mass_channels)]
        if self.model.walls.collector:
            values.append('collector:' + self.model.walls.collector['id'] + ':current_A')
        return values

    def _temperature(self, moments):
        if not moments:
            return np.nan
        densities = np.concatenate([row['density'][self.temperature_slice] for row in moments])
        total = densities.sum()
        if not total:
            return np.nan
        temperatures = np.concatenate([row['mean'][self.temperature_slice] for row in moments])
        return float(np.nansum(densities * temperatures) / total)

    def _observe_snapshot(self, snap):
        m = self.model
        moments = [kinetic_moments(snap['P'][:, j], grid.e, grid.vz, grid.mass)
                   for j, grid in enumerate(m.walls.grids[:-1])]
        e = kinetic_moments(snap['F'], m.ge.e, m.ge.vz, m.ge.mass)
        neutral = [row for row, state in zip(moments, m.states) if not state['charge']]
        # The trace of the random kinetic stress yields partial pressure in Pa.
        partial = np.array([0.1 * KB * row['density'][self.mass_cell] * np.nan_to_num(row['mean'][self.mass_cell])
                            for row in moments])
        all_pressure = np.sum([0.1 * KB * row['density'] * np.nan_to_num(row['mean'])
                               for row in neutral], axis=0)
        mass = []
        aperture_flux = None
        for channel in self.mass_channels:
            if channel['mode'] == 'neutral':
                source = partial
            else:
                if aperture_flux is None:
                    aperture_flux = np.array([
                        self.mass_aperture * float((snap['P'][self.mass_cell, j] * grid.vperp / np.pi).sum())
                        if m.charges[j] else 0. for j, grid in enumerate(m.walls.grids[:-1])])
                source = aperture_flux
            mass.append(float(source @ channel['weights']) + channel['offset_A'])
        wire_T = m.filament.temperature_at(snap['time_s']) if m.filament else np.nan
        optics, ideal_ew = self.optics.evaluate(snap, moments)
        return optics, ideal_ew, mass, self._temperature(neutral), self._temperature([e]), wire_T, float(np.mean(all_pressure))

    def evaluate(self):
        m = self.model
        times = np.asarray([snap['time_s'] for snap in m.snapshots])
        optics, ideal_ew, raw_mass, gas, electron, filament, pressure = map(np.asarray, zip(*(
            self._observe_snapshot(snap) for snap in m.snapshots)))
        emission, reference, probe, stray = causal_average(times, optics, self.optics.exposure).transpose(1, 0, 2)
        wavelength = self.optics.wavelength
        transmission = probe / reference
        emission_band = np.trapezoid(emission, wavelength, axis=1)
        equivalent_width = np.trapezoid(1. - transmission, wavelength, axis=1)
        signals = {'pressure:gas_Pa': pressure, 'temperature:filament_K': filament,
                   'temperature:gas_K': instrument_response(times, gas, self.thermal_tau),
                   'temperature:electrons_K': instrument_response(times, electron, self.thermal_tau),
                   'optics:emission_W_cm2_sr': emission_band, 'optics:equivalent_width_nm': equivalent_width}
        for name, temp in self.walls_K.items():
            signals['temperature:wall_' + name + '_K'] = np.full_like(times, temp)
        mass = np.array([instrument_response(times, raw_mass[:, i], self.mass_tau)
                         for i in range(len(self.mass_channels))]).T
        for channel, data in zip(self.mass_channels, mass.T):
            signals['mass:' + channel['id'] + ':signal_A'] = data
        collector = self._collector(times)
        if collector:
            signals['collector:' + collector['id'] + ':current_A'] = collector['net_current_A']
        balance, quality = self._balance()
        return dict(times=times, signals=signals, emission=emission, reference=reference, probe=probe,
                    stray=stray, total=emission + probe + stray, transmission=transmission, ideal_ew=ideal_ew,
                    raw_mass=raw_mass, mass=mass, collector=collector, gas=gas, electron=electron,
                    balances=balance, quality=quality)

    def _collector(self, times):
        m = self.model
        collector = m.walls.collector
        if collector is None:
            return None
        j = collector['index']
        area = m.chamber.section_cm2
        counts = np.array([snap['wall_counts'][j, :, 3] for snap in m.snapshots]) * area
        energy = np.array([snap['wall_heat'][j] for snap in m.snapshots]) * area * 1e-7
        charge = np.array([snap['wall_charge'][j] for snap in m.snapshots]) * area * elementary_charge
        flux = interval_rate(times, counts)
        return dict(id=collector['id'], count=counts, flux=flux, current=flux * m.walls.charges * elementary_charge,
                    charge_C=charge, net_current_A=interval_rate(times, charge), energy_J=energy,
                    power_W=interval_rate(times, energy))

    def _balance(self):
        m = self.model
        area = m.chamber.section_cm2
        masses = np.array([next(s['mass_u'] for s in m.states if s['element'] == element)
                           * atomic_mass * 1e3 for element in m.data.elements])
        rows = []
        errors = []
        initial_charge_inventory = (float(m.initial.sum(axis=0) @ abs(m.charges))
                                    + float(m.initial_F.sum())) * m.dz
        for snap in m.snapshots:
            injected = snap['source_heavy'].sum(axis=0) * m.dz
            electrons = float(snap['source_electrons'].sum()) * m.dz
            source_n = injected @ m.nuclear_counts
            source_q = float(injected @ m.charges) - electrons
            wall_n = snap['wall_retained'] @ m.nuclear_counts
            wall_q = snap['wall_charge']
            wall_u = snap['wall_heat']
            dn = snap['gas_nuclei'] - m.initial_nuclei + wall_n.sum(axis=0) - source_n
            dq = snap['gas_charge'] - m.initial_charge + wall_q.sum() - source_q
            dU = (snap['gas_energy'] - m.initial_energy + wall_u.sum() + snap['profile_heat']
                  - snap['field_work'] - snap['photon_work'] - snap['source_energy'])
            dp = snap['wall_momentum_error']
            scale_n = np.maximum(m.initial_nuclei + source_n, 1.)
            gas_charge_inventory = (float(snap['n'].sum(axis=0) @ abs(m.charges))
                                    + float(snap['F'].sum())) * m.dz
            scale_q = max(initial_charge_inventory + electrons + float(injected @ abs(m.charges)),
                          gas_charge_inventory, float(abs(wall_q).sum()), 1.)
            scale_U = max(abs(m.initial_energy), abs(snap['gas_energy']), float(abs(wall_u).sum()),
                          abs(snap['source_energy']), abs(snap['photon_work']), abs(snap['field_work']), 1e-100)
            scale_p = max(snap['wall_momentum_scale'], 1e-100)
            field = snap['field']
            power = lambda spectrum: float(spectrum @ m.w) * area * 1e-7
            radiation_residual = field['maximum_relative_balance_residual']
            errors.append((float(max(abs(dn) / scale_n)), abs(dq) / scale_q, abs(dU) / scale_U,
                           abs(dp) / scale_p, radiation_residual))
            row = dict(time_s=snap['time_s'], nuclei_residual_max=float(max(abs(dn))) * area,
                       mass_residual_g=float(dn @ masses) * area, charge_residual_C=dq * area * elementary_charge,
                       energy_residual_J=dU * area * 1e-7, wall_axial_impulse_residual_N_s=dp * area * 1e-5,
                       gas_charge_C=snap['gas_charge'] * area * elementary_charge,
                       source_charge_C=source_q * area * elementary_charge,
                       gas_energy_J=snap['gas_energy'] * area * 1e-7,
                       injected_particle_energy_J=snap['source_energy'] * area * 1e-7,
                       field_work_J=snap['field_work'] * area * 1e-7,
                       net_photon_work_J=snap['photon_work'] * area * 1e-7,
                       line_profile_reservoir_J=snap['profile_heat'] * area * 1e-7,
                       photon_in_W=power(field['incoming_flux'] + field.get('internal_injected_flux', np.zeros_like(m.w))),
                       photon_out_W=power(field['outgoing_left_flux'] + field['outgoing_right_flux']),
                       photon_emitted_W=power(field['true_emitted_flux']),
                       photon_absorbed_W=power(field['true_absorbed_flux']),
                       radiation_max_relative_residual=radiation_residual)
            for j, element in enumerate(m.data.elements):
                row[f'{element}_gas_nuclei'] = float(snap['gas_nuclei'][j]) * area
                row[f'{element}_source_nuclei'] = float(source_n[j]) * area
                row[f'{element}_residual_nuclei'] = float(dn[j]) * area
            for i, name in enumerate(m.walls.names):
                row[f'{name}_charge_C'] = float(wall_q[i]) * area * elementary_charge
                row[f'{name}_energy_J'] = float(wall_u[i]) * area * 1e-7
                row[f'{name}_axial_impulse_N_s'] = float(snap['wall_momentum'][i]) * area * 1e-5
                for j, element in enumerate(m.data.elements):
                    row[f'{name}_{element}_retained_nuclei'] = float(wall_n[i, j]) * area
            rows.append(row)
        quality = {}
        for name, value, tolerance in zip(('nuclei', 'charge', 'energy', 'wall_axial_momentum', 'radiation'),
                                          np.max(errors, axis=0), (1e-9, 1e-9, 1e-6, 1e-9, 1e-8)):
            quality['twin_' + name + '_status'] = 'passed' if value < tolerance else 'failed'
            quality['twin_' + name + '_max_relative_residual'] = float(value)
        return rows, quality

    def core_scales(self, mass_weights):
        m = self.model
        final = m.snapshots[-1]
        nuclei = m.initial_nuclei + m.sources.nuclei()
        number_scale = max(float(nuclei.sum()), float(m.initial_F.sum() + final['source_electrons'].sum()) * m.dz, 1.)
        mass_scale = max(float(nuclei @ mass_weights), 1e-300)
        energy_scale = max(abs(m.initial_energy), abs(final['gas_energy']), abs(final['source_energy']),
                           max(float(abs(snap['wall_heat']).sum()) for snap in m.snapshots),
                           max(abs(snap['photon_work']) for snap in m.snapshots),
                           max(abs(snap['field_work']) for snap in m.snapshots), 1e-100)
        density_scale = max(float(m.initial.sum() + final['source_heavy'].sum()),
                            float(m.initial_F.sum() + final['source_electrons'].sum()), 1.)
        return number_scale, mass_scale, energy_scale, density_scale

    def core_balance_failures(self):
        from result_store import kinetic_residuals

        m = self.model
        density_scale = self.core_scales(np.ones(len(m.data.elements)))[-1]
        particles, electrons = kinetic_residuals(m)
        failures = []
        if max(float(abs(particles).max()), float(abs(electrons).max())) >= 1e-9 * density_scale:
            failures.append('kinetic_status')
        if max(s['reaction_photon_residual'] for s in m.snapshots) >= 1e-8:
            failures.append('reaction_photon_status')
        return failures

    def metrics(self, data):
        result = {}
        times = data['times']
        for name, values in data['signals'].items():
            if np.all(np.isfinite(values)):
                result[name + ':peak_abs'] = float(np.max(abs(values)))
                result[name + ':time_integral'] = float(np.trapezoid(values, times))
                result[name + ':final'] = float(values[-1])
        if data['collector']:
            c = data['collector']
            result['collector:' + c['id'] + ':collected_charge_C'] = float(c['charge_C'][-1])
        return result

    def _comparison(self, data):
        times = data['times']
        spectra = {'optics:transmission': data['transmission'], 'optics:emission_W_cm2_sr_nm': data['emission'],
                   'optics:total_W_cm2_sr_nm': data['total']}
        for row in self.measurements:
            signal = row['signal']
            if signal in spectra:
                values = [np.interp(row['wavelength_nm'], self.optics.wavelength, line) for line in spectra[signal]]
            else:
                values = data['signals'][signal]
            prediction = float(np.interp(row['time_s'], times, values))
            if not np.isfinite(prediction):
                yield dict(row, predicted='', residual='', normalized_residual='', status='undefined')
                continue
            residual = prediction - row['value']
            yield dict(row, predicted=prediction, residual=residual,
                       normalized_residual=residual / row['sigma'] if row['sigma'] is not None else '', status='compared')

    def export(self, folder, core_quality, data=None):
        folder.mkdir(parents=True, exist_ok=True)
        data = self.evaluate() if data is None else data
        times = data['times']
        m = self.model
        segments = [m.filament.at(t) if m.filament else None for t in times]
        m.walls.export(folder)
        write_csv(folder / 'balances.csv', data['balances'], list(data['balances'][0]))
        wave = self.optics.wavelength
        spectra = ['emission', 'reference', 'probe', 'stray', 'total']
        spectral_fields = [key + '_W_cm2_sr_nm' for key in spectra]
        write_csv(folder / 'optics.csv',
                  (dict(time_s=t, wavelength_nm=x, transmission=data['transmission'][i, j],
                        **{key: data[name][i, j] for key, name in zip(spectral_fields, spectra)})
                   for i, t in enumerate(times) for j, x in enumerate(wave)),
                  ['time_s', 'wavelength_nm', 'transmission', *spectral_fields])
        signals = data['signals']
        write_csv(folder / 'time_signals.csv',
                  (dict(time_s=t, intrinsic_equivalent_width_nm=data['ideal_ew'][i],
                        **{key: float(values[i]) if np.isfinite(values[i]) else '' for key, values in signals.items()})
                   for i, t in enumerate(times)), ['time_s', 'intrinsic_equivalent_width_nm', *signals])
        write_csv(folder / 'mass.csv',
                  (dict(time_s=t, id=channel['id'], mode=channel['mode'], mz=channel['mz'],
                        raw_A=data['raw_mass'][i, j], signal_A=data['mass'][i, j])
                   for i, t in enumerate(times) for j, channel in enumerate(self.mass_channels)),
                  ['time_s', 'id', 'mode', 'mz', 'raw_A', 'signal_A'])
        def optional(value):
            return float(value) if np.isfinite(value) else ''
        write_csv(folder / 'temperature.csv',
                  (dict(time_s=t, gas_K=optional(data['gas'][i]), electron_K=optional(data['electron'][i]),
                        gas_sensor_K=optional(signals['temperature:gas_K'][i]),
                        electron_sensor_K=optional(signals['temperature:electrons_K'][i]),
                        filament_K=optional(signals['temperature:filament_K'][i]),
                        filament_emitted_W=segments[i]['band_emitted_W'] if segments[i] else 0.,
                        filament_coupled_W=segments[i]['band_coupled_W'] if segments[i] else 0.,
                        filament_electron_A=segments[i]['electron_current_A'] if segments[i] else 0.,
                        **{name + '_wall_K': temp for name, temp in self.walls_K.items()})
                   for i, t in enumerate(times)),
                  ['time_s', 'gas_K', 'electron_K', 'gas_sensor_K', 'electron_sensor_K', 'filament_K',
                   'filament_emitted_W', 'filament_coupled_W', 'filament_electron_A',
                   *(name + '_wall_K' for name in self.walls_K)])
        write_csv(folder / 'collector.csv', self._collector_rows(data),
                  ['time_s', 'collector', 'species', 'collected_particles', 'collected_particles_s',
                   'current_A', 'cumulative_charge_C', 'cumulative_energy_J', 'power_W'])
        comparison_path = folder / 'measurement_comparison.csv'
        if self.measurements:
            write_csv(comparison_path, self._comparison(data),
                      ['time_s', 'signal', 'wavelength_nm', 'value', 'sigma',
                       'predicted', 'residual', 'normalized_residual', 'status'])
        else:
            comparison_path.unlink(missing_ok=True)
        write_json(folder / 'summary.json', dict(geometry=m.chamber.metadata(), optical_path_cm=self.optics.length_cm,
                                               pump_residence_s=1 / m.walls.pump_frequency if m.walls.pump_frequency else None,
                                               metrics=self.metrics(data), quality=dict(core_quality, **data['quality']),
                                               compared_measurements=len(self.measurements),
                                               model='axial kinetic cells with radially averaged wall access and chord optics'))
        if self.plots:
            self._plot(folder / 'diagnostics.png', data)
        else:
            (folder / 'diagnostics.png').unlink(missing_ok=True)
        return data['quality']

    def _collector_rows(self, data):
        c = data['collector']
        if c is None:
            return
        ids = [s['id'] for s in self.model.states] + ['e']
        for i, t in enumerate(data['times']):
            yield dict(time_s=t, collector=c['id'], species='total', current_A=c['net_current_A'][i],
                       collected_particles=float(c['count'][i].sum()), collected_particles_s=float(c['flux'][i].sum()),
                       cumulative_charge_C=c['charge_C'][i], cumulative_energy_J=c['energy_J'][i], power_W=c['power_W'][i])
            for j, ident in enumerate(ids):
                if c['count'][i, j]:
                    yield dict(time_s=t, collector=c['id'], species=ident, collected_particles=c['count'][i, j],
                               collected_particles_s=c['flux'][i, j], current_A=c['current'][i, j],
                               cumulative_charge_C=c['count'][i, j] * self.model.walls.charges[j] * elementary_charge)

    def _plot(self, path, data):
        from matplotlib.figure import Figure

        fig = Figure(figsize=(12, 9), layout='constrained')
        axes = fig.subplots(3, 2).ravel()
        times = data['times']
        signal = data['signals']
        i = int(np.argmax(abs(signal['optics:equivalent_width_nm'])))
        t_us = times * 1e6
        wave = self.optics.wavelength
        axes[0].plot(wave, data['emission'][i])
        axes[0].set(title=f'Эмиссия газа · {t_us[i]:.4g} мкс', xlabel='Длина волны, нм',
                    ylabel='Вт/(см²·ср·нм)')
        axes[1].plot(wave, 1. - data['transmission'][i], color='tab:orange')
        axes[1].set(title=f'Поглощение зонда · {t_us[i]:.4g} мкс', xlabel='Длина волны, нм', ylabel='Доля')
        for j, channel in enumerate(self.mass_channels):
            axes[2].plot(t_us, data['mass'][:, j], label=channel['id'])
        axes[2].set(title='Масс-спектрометр', xlabel='Время, мкс', ylabel='Сигнал, А')
        if data['mass'].size and np.min(data['mass']) > 0 and np.max(data['mass']) / np.min(data['mass']) > 30:
            axes[2].set_yscale('log')
        for key, label in [('gas_K', 'Газ'), ('electrons_K', 'Электроны'), ('filament_K', 'Проволока'),
                           ('wall_side_K', 'Боковая стенка')]:
            values = signal['temperature:' + key]
            if np.any(np.isfinite(values)):
                axes[3].plot(t_us, values, label=label)
        axes[3].set(title='Температура', xlabel='Время, мкс', ylabel='К')
        c = data['collector']
        if c:
            axes[4].plot(t_us, c['net_current_A'], label='Сумма')
            charges = self.model.walls.charges
            for mask, label in [(charges > 0, 'Положительные ионы'), (charges < 0, 'Отрицательные частицы')]:
                current = c['current'][:, mask].sum(axis=1)
                if np.any(current):
                    axes[4].plot(t_us, current, linestyle='--', label=label)
        axes[4].set(title='Коллектор', xlabel='Время, мкс', ylabel='Ток, А')
        axes[5].plot(t_us, 1e3 * signal['pressure:gas_Pa'], color='tab:green')
        axes[5].set(title='Давление нейтрального газа', xlabel='Время, мкс', ylabel='мПа')
        axes[5].ticklabel_format(useOffset=False, axis='y', style='plain')
        for ax in axes[:2]:
            ax.ticklabel_format(useOffset=False, axis='x', style='plain')
        for ax in axes:
            ax.grid(alpha=.2)
            if ax.get_legend_handles_labels()[0]:
                ax.legend()
        g = self.model.chamber
        fig.suptitle(f'Цилиндрическая камера  ·  L {g.length_cm:g} см  ·  D {g.diameter_cm:g} см', fontsize=16)
        fig.savefig(path, dpi=145)
