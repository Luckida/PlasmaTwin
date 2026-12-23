"""Axial cylinder geometry and external filament/particle source inputs."""
from copy import deepcopy
from dataclasses import asdict, dataclass
from math import isfinite, pi, sqrt
import csv
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, c, elementary_charge, h

KB_EV = Boltzmann / elementary_charge


def number(value, name, minimum=0., maximum=float('inf')):
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise ValueError(f'{name}: требуется число.') from None
    if isinstance(value, bool) or not isfinite(x) or not minimum <= x <= maximum:
        raise ValueError(f'{name}: число должно лежать в [{minimum:g}, {maximum:g}].')
    return x


def positive(value, name):
    x = number(value, name)
    if x <= 0:
        raise ValueError(f'{name}: требуется число > 0.')
    return x


def keys(options, allowed, name):
    if not isinstance(options, dict):
        raise ValueError(f'{name}: требуется объект JSON.')
    extra = set(options) - set(allowed)
    if extra:
        raise ValueError(f'{name}: неизвестные параметры {", ".join(sorted(extra))}.')


@dataclass(frozen=True)
class Cylinder:
    length_cm: float
    diameter_cm: float

    @classmethod
    def from_options(cls, options):
        return cls(positive(options.get('length_cm'), 'chamber.length_cm'),
                   positive(options.get('diameter_cm'), 'chamber.diameter_cm'))

    @property
    def radius_cm(self):
        return self.diameter_cm / 2

    @property
    def section_cm2(self):
        return pi * self.radius_cm**2

    @property
    def volume_cm3(self):
        return self.section_cm2 * self.length_cm

    @property
    def lateral_cm2(self):
        return pi * self.diameter_cm * self.length_cm

    def chord_cm(self, impact_cm):
        b = number(impact_cm, 'optics.impact_cm', -self.radius_cm, self.radius_cm)
        length = 2 * sqrt(max(0., self.radius_cm**2 - b**2))
        if length == 0:
            raise ValueError('Оптическая хорда должна проходить через внутреннюю область камеры.')
        return length

    def metadata(self):
        surface = self.lateral_cm2 + 2 * self.section_cm2
        return dict(asdict(self), section_cm2=self.section_cm2, volume_cm3=self.volume_cm3,
                    lateral_cm2=self.lateral_cm2, inner_surface_cm2=surface,
                    surface_to_volume_cm_inv=surface / self.volume_cm3,
                    length_to_diameter=self.length_cm / self.diameter_cm)


def planck_radiance(wavelength_nm, temperature_K):
    """Spectral radiance B_lambda in W cm^-2 sr^-1 nm^-1."""
    wavelength_m = np.asarray(wavelength_nm, dtype=float) * 1e-9
    x = h * c / (wavelength_m * Boltzmann * temperature_K)
    return 2 * h * c**2 / wavelength_m**5 / np.expm1(np.minimum(x, 700.)) * 1e-13


def particle_feed(item, geometry, end, ident, window=None, temperature=None):
    keys(item, ('id', 'species', 'particles_s', 'position_fraction', 'width_cm',
                'start_s', 'stop_s', 'distribution'), 'chamber.feeds')
    species = item.get('species')
    if not isinstance(species, str) or not species.strip():
        raise ValueError('Поток частиц требует species.')
    strength = number(item.get('particles_s'), 'particles_s')
    position = number(item.get('position_fraction', .5), 'position_fraction', 0., 1.)
    start, stop = window or (item.get('start_s', 0.), item.get('stop_s', end))
    start = number(start, 'start_s', 0., end)
    stop = number(stop, 'stop_s', 0., end)
    if start >= stop:
        raise ValueError('Для потока частиц требуется start_s < stop_s.')
    row = dict(id=item.get('id', ident), mode='electrons' if species in ('e', 'e-') else 'particles',
               species=species, position_cm=position * geometry.length_cm,
               width_cm=number(item.get('width_cm', 0.), 'width_cm'),
               start_s=start, stop_s=stop, rate_cm2_s=strength / geometry.section_cm2)
    if 'distribution' in item:
        row['distribution'] = deepcopy(item['distribution'])
    elif temperature is not None:
        row['flux_temperature_K'] = temperature
    return row


class Filament:
    """Prescribed temperature and extracted emission. The power supply is external."""

    def __init__(self, cfg, geometry, end, root):
        keys(cfg, ('length_cm', 'diameter_cm', 'position_fraction', 'temperature_K',
                   'temperature_csv', 'start_s', 'stop_s', 'emissivity', 'radiation_coupling',
                   'radiation_band_nm', 'radiation_points', 'thermionic', 'particles'),
             'chamber.filament')
        length = positive(cfg.get('length_cm'), 'filament.length_cm')
        diameter = positive(cfg.get('diameter_cm'), 'filament.diameter_cm')
        if diameter >= geometry.diameter_cm:
            raise ValueError('Диаметр проволоки должен быть меньше диаметра камеры.')
        self.area_cm2 = pi * length * diameter
        self.emissivity = number(cfg.get('emissivity', 0.), 'filament.emissivity', 0., 1.)
        coupling = number(cfg.get('radiation_coupling', 0.), 'filament.radiation_coupling', 0., 1.)
        fraction = number(cfg.get('position_fraction', .5), 'filament.position_fraction', 0., 1.)
        self.position_cm = fraction * geometry.length_cm
        band = cfg.get('radiation_band_nm', [200., 12000.])
        if not isinstance(band, list) or len(band) != 2:
            raise ValueError('filament.radiation_band_nm: [нижняя, верхняя] длины волны.')
        low, high = [positive(x, 'filament.radiation_band_nm') for x in band]
        points = cfg.get('radiation_points', 121)
        if low >= high or type(points) is not int or not 20 <= points <= 4000:
            raise ValueError('Полоса проволоки должна возрастать, radiation_points от 20 до 4000.')
        wavelengths = np.geomspace(low, high, points)
        start = number(cfg.get('start_s', 0.), 'filament.start_s', 0., end)
        stop = number(cfg.get('stop_s', end), 'filament.stop_s', 0., end)
        if start >= stop:
            raise ValueError('filament.start_s < filament.stop_s.')
        history = self._history(cfg, Path(root), start, stop)
        self.stop_s = stop
        self.end_temperature_K = history[-1][1]
        history = [row for row in history if row[0] < stop]
        thermo = cfg.get('thermionic', {})
        keys(thermo, ('current_A', 'work_function_eV', 'richardson_A_cm2_K2',
                      'collection_fraction', 'current_limit_A'), 'filament.thermionic')
        if 'current_A' in thermo and ({'work_function_eV', 'richardson_A_cm2_K2'} & set(thermo)):
            raise ValueError('Задайте измеренный current_A или параметры Ричардсона.')
        if thermo and 'current_A' not in thermo:
            work_function = positive(thermo.get('work_function_eV'), 'thermionic.work_function_eV')
            richardson = positive(thermo.get('richardson_A_cm2_K2'), 'thermionic.richardson_A_cm2_K2')
        efficiency = number(thermo.get('collection_fraction', 1.), 'thermionic.collection_fraction', 0., 1.)
        limit = number(thermo['current_limit_A'], 'thermionic.current_limit_A') if 'current_limit_A' in thermo else float('inf')

        self.segments = []
        self.sources = []
        particles = cfg.get('particles', [])
        if not isinstance(particles, list):
            raise ValueError('filament.particles: нужен список потоков.')
        for k, ((left, temp), right) in enumerate(zip(history, [row[0] for row in history[1:]] + [stop])):
            emitted = 0.
            if thermo:
                if 'current_A' in thermo:
                    emitted = number(thermo['current_A'], 'thermionic.current_A')
                else:
                    emitted = (self.area_cm2 * richardson * temp**2 * np.exp(-work_function / (KB_EV * temp)))
            current = min(float(emitted) * efficiency, limit)
            band_power = float(self.area_cm2 * self.emissivity * pi
                               * np.trapezoid(planck_radiance(wavelengths, temp), wavelengths))
            coupled = band_power * coupling
            prefix = f'filament_{k + 1}'
            self.segments.append(dict(start_s=left, stop_s=right, temperature_K=temp,
                                      electron_current_A=current, band_emitted_W=band_power,
                                      band_coupled_W=coupled))
            if current:
                self.sources.append(particle_feed(
                    dict(species='e', particles_s=current / elementary_charge, position_fraction=fraction),
                    geometry, end, prefix + '_electrons', (left, right), temp))
            if coupled:
                self.sources.append(dict(id=prefix + '_light', mode='radiation', position_cm=self.position_cm,
                                         start_s=left, stop_s=right, direction='both', mu=1.,
                                         spectrum_mode='planck', temperature_K=temp, minimum_nm=low,
                                         maximum_nm=high, points=points, normalization='integral',
                                         multiplier_W_cm2=coupled / geometry.section_cm2))
            for j, item in enumerate(particles):
                keys(item, ('species', 'particles_s', 'distribution', 'width_cm'), 'filament.particles')
                feed = dict(item, position_fraction=fraction)
                self.sources.append(particle_feed(feed, geometry, end, f'{prefix}_particles_{j + 1}',
                                                  (left, right), temp))

    @staticmethod
    def _history(cfg, root, start, stop):
        if 'temperature_csv' not in cfg:
            return [(start, positive(cfg.get('temperature_K'), 'filament.temperature_K'))]
        if 'temperature_K' in cfg:
            raise ValueError('Задайте filament.temperature_K или temperature_csv.')
        with (root / cfg['temperature_csv']).open(encoding='utf-8-sig', newline='') as file:
            reader = csv.DictReader(file)
            if not {'time_s', 'temperature_K'} <= set(reader.fieldnames or []):
                raise ValueError('Журнал проволоки требует time_s,temperature_K.')
            history = [(number(row['time_s'], 'filament time_s', start, stop),
                        positive(row['temperature_K'], 'filament temperature_K')) for row in reader]
        if not history or history[0][0] != start or any(b[0] <= a[0] for a, b in zip(history, history[1:])):
            raise ValueError('Журнал должен начинаться с filament.start_s и строго возрастать.')
        return history

    def at(self, time_s):
        return next((row for row in self.segments if row['start_s'] <= time_s < row['stop_s']), None)

    def temperature_at(self, time_s):
        segment = self.at(time_s)
        if segment:
            return segment['temperature_K']
        return self.end_temperature_K if time_s == self.stop_s else np.nan


def prepare_cylinder(config, root):
    if 'chamber' not in config:
        return config, None, None
    options = config['chamber']
    keys(options, ('length_cm', 'diameter_cm', 'wall_access', 'pump_speed_L_s',
                   'wall_temperature_K', 'filament', 'feeds', 'collector',
                   'diagnostics', 'design'), 'chamber')
    geometry = Cylinder.from_options(options)
    end = positive(config.get('solver', {}).get('t_end_s', 1e-7), 't_end_s')
    cfg = deepcopy(config)
    cfg['thickness_cm'] = geometry.length_cm
    boundary = cfg.setdefault('particle_boundary', {})
    keys(boundary, ('kind', 'walls'), 'particle_boundary для цилиндра')
    if boundary.get('kind', 'walls') != 'walls':
        raise ValueError('Цилиндрическая камера требует particle_boundary.kind=walls.')
    boundary['kind'] = 'walls'
    if cfg.get('electric_field', {}).get('mode', 'prescribed') != 'prescribed':
        raise ValueError('В цилиндрическом режиме поле должно быть заданным (prescribed).')
    feed_list = options.get('feeds', [])
    if not isinstance(feed_list, list):
        raise ValueError('chamber.feeds: нужен список потоков.')
    sources = cfg.setdefault('spatial_sources', [])
    sources.extend(particle_feed(item, geometry, end, f'feed_{k + 1}')
                   for k, item in enumerate(feed_list))
    filament = Filament(options['filament'], geometry, end, root) if 'filament' in options else None
    if filament is not None:
        sources.extend(filament.sources)
        times = cfg.setdefault('solver', {}).setdefault('extra_times_s', [])
        times.extend(t for row in filament.segments for t in (row['start_s'], row['stop_s']))
    return cfg, geometry, filament
