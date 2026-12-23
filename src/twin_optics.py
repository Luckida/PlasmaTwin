"""Synthetic emission/absorption through a cylindrical camera and its detector."""
import csv

import numpy as np
from scipy.special import voigt_profile

from cylinder import keys, number, planck_radiance, positive
from line_diagnostics import C, H, EV, KB, HC_EV_CM
from molecular_photo import HC_EV_NM


def causal_average(times, values, exposure):
    """Average a piecewise-linear signal over an exposure ending at t."""
    if exposure == 0:
        return values
    shape = (-1,) + (1,) * (values.ndim - 1)
    dt = np.diff(times).reshape(shape)
    slopes = np.diff(values, axis=0) / dt
    cumulative = np.concatenate([np.zeros_like(values[:1]),
                                 np.cumsum(.5 * (values[:-1] + values[1:]) * dt, axis=0)])
    left = times - exposure
    j = np.searchsorted(times, left, side='right').clip(1, len(times) - 1) - 1
    step = (left - times[j]).reshape(shape)
    left_area = cumulative[j] + values[j] * step + .5 * slopes[j] * np.maximum(step, 0.)**2
    return (cumulative - left_area) / exposure


class TwinOptics:
    def __init__(self, model, cfg):
        keys(cfg, ('view', 'position_fraction', 'impact_cm', 'wavelength_min_nm', 'wavelength_max_nm',
                   'points', 'instrument_fwhm_nm', 'exposure_s', 'probe_radiance_W_cm2_sr_nm',
                   'probe_csv', 'wire_stray_fraction', 'line_components'), 'chamber.diagnostics.optics')
        self.model = model
        self.view = cfg.get('view', 'axial')
        if self.view not in ('axial', 'radial'):
            raise ValueError('optics.view: axial или radial.')
        if self.view == 'radial':
            position = number(cfg.get('position_fraction', .5), 'optics.position_fraction', 0., 1.)
            length = model.chamber.chord_cm(cfg.get('impact_cm', 0.))
            self.path = [(min(int(position * model.cells), model.cells - 1), length)]
        else:
            if {'impact_cm', 'position_fraction'} & set(cfg):
                raise ValueError('impact_cm и position_fraction задаются для радиальной хорды.')
            self.path = [(j, model.dz) for j in range(model.cells)]
        self.length_cm = sum(width for _, width in self.path)
        low = positive(cfg.get('wavelength_min_nm', 1083.), 'optics.wavelength_min_nm')
        high = positive(cfg.get('wavelength_max_nm', 1083.6), 'optics.wavelength_max_nm')
        points = cfg.get('points', 301)
        if low >= high or type(points) is not int or not 3 <= points <= 5000:
            raise ValueError('Оптическая полоса должна возрастать, points от 3 до 5000.')
        self.wavelength = np.linspace(low, high, points)
        self.sigma_lsf = number(cfg.get('instrument_fwhm_nm', 0.), 'instrument_fwhm_nm') / 2.354820045
        self.exposure = number(cfg.get('exposure_s', 0.), 'optics.exposure_s')
        self.wire_stray = number(cfg.get('wire_stray_fraction', 0.), 'optics.wire_stray_fraction', 0., 1.)
        if self.wire_stray and model.filament is None:
            raise ValueError('Для wire_stray_fraction задайте filament.')
        self.extended = (max(low - 5 * self.sigma_lsf, low / 2), high + 5 * self.sigma_lsf)
        self.probe = positive(cfg.get('probe_radiance_W_cm2_sr_nm', 1.), 'probe_radiance_W_cm2_sr_nm')
        self.probe_table = self._probe_csv(cfg) if 'probe_csv' in cfg else None
        self.lines = self._read_lines(cfg.get('line_components', {}))
        self.molecules = [r for r in model.molecular_photo.rows
                          if HC_EV_NM / r['e'][-1] <= self.extended[1]
                          and HC_EV_NM / r['e'][0] >= self.extended[0]]

    def _probe_csv(self, cfg):
        if 'probe_radiance_W_cm2_sr_nm' in cfg:
            raise ValueError('Задайте probe_csv или probe_radiance_W_cm2_sr_nm.')
        with (self.model.root / cfg['probe_csv']).open(encoding='utf-8-sig', newline='') as stream:
            reader = csv.DictReader(stream)
            if not {'wavelength_nm', 'radiance_W_cm2_sr_nm'} <= set(reader.fieldnames or []):
                raise ValueError('probe_csv: wavelength_nm,radiance_W_cm2_sr_nm.')
            rows = [(positive(row['wavelength_nm'], 'wavelength_nm'),
                     positive(row['radiance_W_cm2_sr_nm'], 'radiance_W_cm2_sr_nm')) for row in reader]
        if len(rows) < 2:
            raise ValueError('probe_csv: нужно не менее двух точек.')
        x, y = np.array(rows).T
        if np.any(np.diff(x) <= 0) or x[0] > self.extended[0] or x[-1] < self.extended[1]:
            raise ValueError('probe_csv должен покрывать диапазон спектра с запасом 5σ прибора.')
        return x, y

    def _read_lines(self, splits):
        model = self.model
        decay = np.zeros(model.ns)
        for row in model.data.lines:
            decay[model.index[row['upper']]] += float(row['A_s'])
        line_ids = {row['id'] for row in model.data.lines if row.get('spectral_kind') != 'two_photon'}
        keys(splits, line_ids, 'optics.line_components')
        lines = []
        emitting = {row['id'] for row in model.lines if row['sp'] is not None and not row['two']}
        for row in model.data.lines:
            if row.get('spectral_kind') == 'two_photon':
                continue
            i, j = model.index[row['lower']], model.index[row['upper']]
            gap = (model.states[j]['energy_cm1'] - model.states[i]['energy_cm1']) * HC_EV_CM
            if gap <= 0 or float(row['A_s']) <= 0:
                continue
            wave = C / (gap * EV / H) * 1e7
            components = [(wave, 1.)]
            if row['id'] in splits:
                if not isinstance(splits[row['id']], list) or not splits[row['id']]:
                    raise ValueError('line_components: нужен непустой список компонент.')
                components = []
                for part in splits[row['id']]:
                    keys(part, ('wavelength_nm', 'weight'), 'line_components')
                    components.append((positive(part.get('wavelength_nm'), 'wavelength_nm'),
                                       positive(part.get('weight'), 'weight')))
                if not np.isclose(sum(weight for _, weight in components), 1., rtol=0., atol=1e-8):
                    raise ValueError('Веса компонент одной линии должны суммироваться к 1.')
            gamma = (decay[i] + decay[j]) / (4 * np.pi)
            ratio = model.states[j]['g'] / model.states[i]['g']
            for wavelength, weight in components:
                # Include lines that could enter the band through Doppler shifts.
                if self.extended[0] * .9 <= wavelength <= self.extended[1] * 1.1:
                    lines.append((i, j, C * 1e7 / wavelength, float(row['A_s']) * weight, gamma, ratio,
                                  row['id'] in emitting))
        return lines

    def _line_profiles(self, snapshot, moments):
        result = []
        lo, hi = self.extended
        nodes = [np.linspace(lo, hi, len(self.wavelength)), self.wavelength]
        for r in self.molecules:
            wave = HC_EV_NM / r['e']
            edges = np.array([np.nextafter(wave[-1], 0.), np.nextafter(wave[0], np.inf)])
            wave = np.r_[wave, edges]
            nodes.append(wave[(wave >= lo) & (wave <= hi)])
        if self.sigma_lsf:
            # At least eight nodes per Gaussian FWHM even for a small LSF.
            span = hi - lo
            step = max(self.sigma_lsf / 4, span / 20000)
            nodes.append(np.linspace(lo, hi, int(np.ceil(span / step)) + 1))
        offsets = np.r_[-np.geomspace(6, 180, 24)[::-1], np.linspace(-6, 6, 97), np.geomspace(6, 180, 24)]
        for i, j, nu, A, gamma, ratio, emitting in self.lines:
            for z, _ in self.path:
                if not (snapshot['n'][z, i] or snapshot['n'][z, j]):
                    continue
                shapes = []
                for k in (i, j):
                    kind = 'parallel' if self.view == 'axial' else 'perpendicular'
                    temp = moments[k][kind][z]
                    temp = float(temp) if np.isfinite(temp) else self.model.Tn
                    velocity = moments[k]['velocity'][z] if self.view == 'axial' else 0.
                    if abs(velocity) >= .1 * C:
                        raise ValueError('Оптическая диагностика требует нерелятивистских скоростей.')
                    center = nu * (1. + velocity / C)
                    mass = self.model.gh[self.model.states[k]['element']].mass
                    sigma = nu / C * np.sqrt(KB * max(0., temp) / mass)
                    f = center + offsets * max(sigma, gamma)
                    wavelengths = C * 1e7 / f[f > 0]
                    nodes.append(wavelengths[(wavelengths >= lo) & (wavelengths <= hi)])
                    shapes.append((center, sigma))
                result.append((z, i, j, nu, A, gamma, ratio, emitting, *shapes))
        return np.unique(np.concatenate(nodes)), result

    def _instrument(self, x, signals):
        if self.sigma_lsf == 0.:
            return np.array([np.interp(self.wavelength, x, row) for row in signals])
        # The same calibrated response acts on emission, probe and reference.
        w = .5 * (np.r_[np.diff(x), 0.] + np.r_[0., np.diff(x)])
        result = np.empty((len(signals), len(self.wavelength)))
        for first in range(0, len(self.wavelength), 128):
            target = self.wavelength[first:first + 128]
            response = np.exp(-.5 * ((target[:, None] - x) / self.sigma_lsf)**2) * w
            response /= response.sum(axis=1, keepdims=True)
            result[:, first:first + len(target)] = signals @ response.T
        return result

    def evaluate(self, snapshot, moments):
        x, profiles = self._line_profiles(snapshot, moments)
        nu_grid = C * 1e7 / x
        opacity = {z: np.zeros_like(x) for z, _ in self.path}
        emit = {z: np.zeros_like(x) for z, _ in self.path}
        for r in self.molecules:
            e = HC_EV_NM / x
            sigma = np.interp(e, r['e'], r['cross'], left=0., right=0.)
            sigma[e < r['threshold']] = 0.
            for z, _ in self.path:
                opacity[z] += snapshot['n'][z, r['i']] * sigma
        for z, i, j, nu, A, gamma, ratio, emitting, low, high in profiles:
            population = snapshot['n'][z]
            lower = population[i] * voigt_profile(nu_grid - low[0], low[1], gamma)
            upper = population[j] * voigt_profile(nu_grid - high[0], high[1], gamma)
            opacity[z] += A * (C / nu)**2 / (8 * np.pi) * (ratio * lower - upper)
            if emitting:
                emit[z] += upper * A * H * nu / (4 * np.pi) * 1e-7 * (C * 1e7 / x**2)
        total_tau = np.zeros_like(x)
        emission = np.zeros_like(x)
        for z, dz in self.path:
            tau = opacity[z] * dz
            total_tau += tau
            if np.any(tau < -30) or np.any(total_tau < -30):
                raise ValueError('Большое оптическое усиление: требуется модель насыщения.')
            escape = np.divide(-np.expm1(-tau), tau, out=np.ones_like(tau), where=tau != 0.)
            emission = emission * np.exp(-tau) + emit[z] * dz * escape
        reference = np.full_like(x, self.probe) if self.probe_table is None else np.interp(x, *self.probe_table)
        transmitted = reference * np.exp(-total_tau)
        stray = np.zeros_like(x)
        if self.wire_stray:
            filament = self.model.filament
            temperature = filament.temperature_at(snapshot['time_s'])
            if np.isfinite(temperature):
                stray = self.wire_stray * filament.emissivity * planck_radiance(x, temperature)
        instrument = self._instrument(x, np.array([emission, reference, transmitted, stray]))
        lo, hi = self.wavelength[[0, -1]]
        in_band = (x >= lo) & (x <= hi)
        ideal_ew = float(np.trapezoid(-np.expm1(-total_tau[in_band]), x[in_band]))
        return instrument, ideal_ew
