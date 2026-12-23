"""Axial face fluxes and transverse wall exchange in a cylindrical chamber.

All cumulative extensive quantities are divided by the axial cross section.
The gas update and surface ledger use the same phase-space event counts.
"""
from dataclasses import dataclass

import numpy as np

from cylinder import keys, number, positive
from particle_kinetics import EV
from wall_boundaries import advect_absorbing
from atomic_database import write_csv


@dataclass(frozen=True)
class WallRule:
    sticking: float
    conversion: float
    target: int | None

    @property
    def loss(self):
        return self.sticking + (1. - self.sticking) * self.conversion


class CylinderWalls:
    enabled = True
    fields = ('incident_cm2', 'quenched_cm2', 'neutralized_cm2', 'stuck_cm2', 'returned_cm2',
              'recombined_atoms_cm2', 'formed_molecules_cm2')

    def __init__(self, model):
        self.model = model
        geometry = model.chamber
        cfg = model.cfg['chamber']
        walls = model.bound.get('walls', {})
        keys(walls, ('left', 'right', 'side'), 'particle_boundary.walls')
        access = cfg.get('wall_access', {})
        keys(access, ('neutral', 'ion', 'electron'), 'chamber.wall_access')
        access = {name: number(access.get(name, 1.), f'wall_access.{name}', 0., 1.)
                  for name in ('neutral', 'ion', 'electron')}
        self.pump_frequency = number(cfg.get('pump_speed_L_s', 0.), 'pump_speed_L_s') * 1000 / geometry.volume_cm3
        self.names = ['left', 'right', 'side', 'pump']
        self.grids = [model.gh[state['element']] for state in model.states] + [model.ge]
        self.charges = np.r_[model.charges, -1]
        self.internal = np.r_[model.internal, 0.]
        self.max_speed = max(float(abs(grid.vz).max()) for grid in self.grids)
        self.targets = set()
        self.recombination = {}
        self.rules = [self._surface_rules(walls.get(name, {}), name) for name in self.names[:3]]
        self.side_rates = [(4. / geometry.diameter_cm) * access[self._kind(j)] * grid.vperp / np.pi
                           for j, grid in enumerate(self.grids)]
        self.collector = self._collector(cfg.get('collector'), geometry)
        self.reset()

    def _kind(self, j):
        if j == self.model.ns:
            return 'electron'
        return 'ion' if self.charges[j] else 'neutral'

    def _surface_rules(self, row, name):
        base = dict(quenching_probability=1., neutralization_probability=1.,
                    sticking_probability=0., electron_absorption_probability=1.)
        keys(row, (*base, 'overrides', 'recombination'), f'walls.{name}')
        base.update({key: number(row[key], f'walls.{name}.{key}', 0., 1.) for key in base if key in row})
        model = self.model
        overrides = {}
        custom = row.get('overrides', {})
        if not isinstance(custom, dict):
            raise ValueError(f'walls.{name}.overrides: нужен объект с настройками по состояниям.')
        for ident, opts in custom.items():
            keys(opts, (*base, 'neutral_product'), f'walls.{name}.overrides.{ident}')
            j = model.ns if ident in ('e', 'e-') else model.data.resolve(ident)
            if j in overrides:
                raise ValueError(f'Повтор правила для {ident} на стенке {name}.')
            overrides[j] = {k: number(v, f'{name}.{ident}.{k}', 0., 1.) if k in base else v
                            for k, v in opts.items()}
        rules = []
        for j, state in enumerate(model.states):
            opts = dict(base, **overrides.get(j, {}))
            candidates = [k for k, s in enumerate(model.states)
                          if not s['charge'] and s.get('is_ground', False)
                          and np.array_equal(model.nuclear_counts[k], model.nuclear_counts[j])
                          and model.internal[k] <= model.internal[j] + 1e-12]
            target = min(candidates, key=lambda k: model.internal[k]) if candidates else None
            if 'neutral_product' in opts:
                target = model.data.resolve(opts['neutral_product'])
                if target not in candidates:
                    raise ValueError(f'Стенка {name}: продукт должен иметь те же ядра, нулевой заряд и допустимую энергию.')
            probability = opts['neutralization_probability'] if state['charge'] else opts['quenching_probability']
            if target == j or (not state['charge'] and target is None):
                probability = 0.
            if probability and target is not None and opts['sticking_probability'] < 1:
                self.targets.add(target)
            rules.append(WallRule(opts['sticking_probability'], probability, target))
        electron = dict(base, **overrides.get(model.ns, {}))
        rules.append(WallRule(electron['electron_absorption_probability'], 0., None))
        self._recombination_rules(row.get('recombination', {}), name)
        return rules

    def _recombination_rules(self, options, name):
        """Effective probability per incident atom; two consumed per molecule."""
        if not isinstance(options, dict):
            raise ValueError(f'walls.{name}.recombination: объект по исходным атомам.')
        m = self.model
        side = self.names.index(name)
        T = m.cfg['chamber'].get('wall_temperature_K', m.Tn)
        T = positive(T.get(name, m.Tn) if isinstance(T, dict) else T, 'wall_temperature_K.' + name)
        for atom, spec in options.items():
            keys(spec, ('product', 'probability'), f'walls.{name}.recombination.{atom}')
            j = m.data.resolve(atom)
            k = m.data.resolve(spec['product'])
            p = number(spec.get('probability'), f'walls.{name}.recombination.{atom}.probability', 0., 1.)
            if ((side, j) in self.recombination or self.charges[j] or self.charges[k]
                    or m.nuclear_counts[j].sum() != 1 or not m.states[k].get('molecular')
                    or not np.array_equal(2 * m.nuclear_counts[j], m.nuclear_counts[k])
                    or self.internal[k] > 2 * self.internal[j]):
                raise ValueError('Рекомбинация на стенке требует 2 одинаковых нейтральных атома и нейтральную молекулу.')
            if not p:
                continue
            g = self.grids[k]
            velocity = np.maximum(g.vz if side == 0 else -g.vz, 0.) if side < 2 else g.vperp
            thermal = g.ion_initial(dict(Ti_K=T), 1.) * velocity
            self.recombination[side, j] = p, k, thermal / thermal.sum()
            self.targets.add(k)

    def _collector(self, options, geometry):
        if options is None:
            return None
        keys(options, ('id', 'face', 'area_cm2', 'efficiency', 'retarding_V', 'species'), 'chamber.collector')
        face = options.get('face', 'right')
        if face not in ('left', 'right'):
            raise ValueError('Коллектор устанавливается на left или right.')
        ident = options.get('id', 'cup')
        if not isinstance(ident, str) or not ident or ':' in ident or ident in self.names:
            raise ValueError('Коллектор: требуется отдельный id без двоеточия.')
        area = positive(options.get('area_cm2'), 'collector.area_cm2')
        if area > geometry.section_cm2:
            raise ValueError('Площадь коллектора превышает сечение камеры.')
        efficiency = number(options.get('efficiency', 1.), 'collector.efficiency', 0., 1.)
        voltage = number(options.get('retarding_V', 0.), 'collector.retarding_V', -1e9, 1e9)
        selected = options.get('species')
        if selected is not None and (not isinstance(selected, list) or not selected):
            raise ValueError('collector.species: непустой список выбранных состояний.')
        model = self.model
        indices = (set(range(model.ns + 1)) if selected is None else
                   {model.ns if name in ('e', 'e-') else model.data.resolve(name) for name in selected})
        fraction = area / geometry.section_cm2 * efficiency
        masks = [fraction * (grid.e[:, None] * grid.mu[None, :]**2 >= self.charges[j] * voltage)
                 if j in indices else 0. for j, grid in enumerate(self.grids)]
        self.names.append(ident)
        return dict(id=ident, face=self.names.index(face), index=len(self.names) - 1,
                    area_cm2=area, efficiency=efficiency, retarding_V=voltage, masks=masks)

    def reset(self):
        size = len(self.names)
        self.counts = np.zeros((size, self.model.ns + 1, len(self.fields)))
        self.heat = np.zeros(size)
        self.charge = np.zeros(size)
        self.retained = np.zeros((size, self.model.ns))
        self.momentum = np.zeros(size)
        self.momentum_error = 0.
        self.momentum_scale = 0.

    def checkpoint(self):
        return (self.counts.copy(), self.heat.copy(), self.charge.copy(), self.retained.copy(),
                self.momentum.copy(), self.momentum_error, self.momentum_scale)

    def restore(self, state):
        (self.counts, self.heat, self.charge, self.retained, self.momentum,
         self.momentum_error, self.momentum_scale) = state

    def snapshot(self):
        return dict(wall_retained=self.retained.copy(), wall_momentum=self.momentum.copy(),
                    wall_momentum_error=self.momentum_error, wall_momentum_scale=self.momentum_scale,
                    gas_nuclei=self.model.totals(), gas_charge=self.model.total_charge(),
                    gas_energy=self.model.total_energy())

    def _record(self, side, j, phase_lost, changed, target, impulse):
        """Account for gas leaving original state and for neutral return."""
        model = self.model
        grid = self.grids[j]
        count = float(phase_lost.sum())
        returned = float(changed.sum()) if target is not None else 0.
        retained = count - returned
        energy = float((phase_lost * (grid.e[:, None] + self.internal[j])).sum())
        if returned:
            energy -= float((changed * (grid.e[:, None] + self.internal[target])).sum())
            model.species_out[target] -= returned
        energy *= EV
        if j == model.ns:
            model.electron_out += count
        else:
            model.species_out[j] += count
            self.retained[side, j] += retained
        model.energy_out += energy
        self.heat[side] += energy
        self.charge[side] += self.charges[j] * count
        self.momentum[side] += float(impulse.sum()) * grid.mass

    def _remove(self, side, j, outgoing):
        grid = self.grids[j]
        amount = float(outgoing.sum())
        self.counts[side, j, :5] += (amount, 0., 0., amount, 0.)
        self._record(side, j, outgoing, None, None, outgoing * grid.vz)

    def _contact(self, side, j, outgoing, radial=False):
        """Split incident flux into unchanged, returned neutral and retained."""
        grid = self.grids[j]
        rule = self.rules[side][j]
        stuck = outgoing * rule.sticking
        converted = (outgoing - stuck) * rule.conversion
        returned = converted if rule.target is not None else np.zeros_like(converted)
        lost = stuck + converted
        reflected = outgoing - lost
        incident = float(outgoing.sum())
        nconverted = float(converted.sum())
        nreturned = float(returned.sum())
        self.counts[side, j, :5] += (incident, nconverted if not self.charges[j] else 0.,
                                 nconverted if j != self.model.ns and self.charges[j] else 0.,
                                 float(stuck.sum()) + nconverted - nreturned,
                                 float(reflected.sum()) + nreturned)
        # At an end face, normal velocity reverses for both returning states.
        net_momentum_phase = lost - returned if radial else outgoing + reflected + returned
        self._record(side, j, lost, returned, rule.target, net_momentum_phase * grid.vz)
        return reflected, returned

    def _recombine(self, side, j, flux):
        """Return products in the gas, and record the heat and impulse at the surface."""
        rule = self.recombination.get((side, j))
        if rule is None:
            return flux, None, None
        p, k, thermal = rule
        lost = flux * p
        per_cell = lost.sum(axis=(-2, -1))
        product = per_cell[..., None, None] * (.5 * thermal)
        consumed = float(per_cell.sum())
        created = float(product.sum())
        a, b = self.grids[j], self.grids[k]
        self.counts[side, j, 0] += consumed
        self.counts[side, j, 5] += consumed
        self.counts[side, k, 6] += created
        self.model.species_out[j] += consumed
        self.model.species_out[k] -= created
        heat = (float((lost * (a.e[:, None] + self.internal[j])).sum())
                - float((product * (b.e[:, None] + self.internal[k])).sum())) * EV
        self.model.energy_out += heat
        self.heat[side] += heat
        self.momentum[side] += a.mass * float((lost * a.vz).sum()) - b.mass * float((product * b.vz).sum())
        return flux - lost, k, product

    def _end_faces(self, dt):
        model = self.model
        dz = model.dz
        substeps = max(1, int(np.ceil(dt * self.max_speed / (.8 * dz))))
        for _ in range(substeps):
            result_f = np.zeros_like(model.F)
            result_p = np.zeros_like(model.P)
            for j, grid in enumerate(self.grids):
                values = model.F if j == model.ns else model.P[:, j]
                if not np.any(values):
                    continue
                result = result_f if j == model.ns else result_p[:, j]
                advected, outgoing = advect_absorbing(values, grid.vz, dt / substeps, dz)
                result += advected
                for side, (z, flux) in enumerate(zip((0, model.cells - 1), outgoing)):
                    if self.collector and side == self.collector['face']:
                        captured = flux * self.collector['masks'][j]
                        flux = flux - captured
                        self._remove(self.collector['index'], j, captured)
                    flux, molecule, formed = self._recombine(side, j, flux)
                    if molecule is not None:
                        result_p[z, molecule] += formed / dz
                    reflected, returned = self._contact(side, j, flux)
                    result[z] += reflected[:, ::-1] / dz
                    target = self.rules[side][j].target
                    if target is not None:
                        result_p[z, target] += returned[:, ::-1] / dz
            model.F, model.P = result_f, result_p

    def _side_and_pump(self, dt):
        model = self.model
        dz = model.dz
        added = np.zeros_like(model.P)
        for j, (grid, rate, rule) in enumerate(zip(self.grids, self.side_rates, self.rules[2])):
            values = model.F if j == model.ns else model.P[:, j]
            if not np.any(values):
                continue
            hazard = rate * dt
            p = self.recombination.get((2, j), (0.,))[0]
            loss = p + (1. - p) * rule.loss
            probability = -np.expm1(-hazard * loss)
            contacts = values * (probability / loss if loss else hazard) * dz
            contacts, molecule, formed = self._recombine(2, j, contacts)
            if molecule is not None:
                added[:, molecule] += formed / dz
            _, returned = self._contact(2, j, contacts, radial=True)
            values *= 1. - probability
            if rule.target is not None:
                added[:, rule.target] += returned / dz
        model.P += added
        probability = -np.expm1(-self.pump_frequency * dt)
        if probability:
            for j, charge in enumerate(model.charges):
                if not charge:
                    leaving = model.P[:, j] * probability
                    self._remove(3, j, leaving * dz)
                    model.P[:, j] -= leaving

    def _gas_momentum(self):
        model = self.model
        signed = 0.
        absolute = 0.
        for j, grid in enumerate(self.grids):
            values = model.F if j == model.ns else model.P[:, j]
            phase = values * grid.vz
            signed += float(phase.sum()) * grid.mass
            absolute += float(abs(phase).sum()) * grid.mass
        return signed * model.dz, absolute * model.dz

    def apply(self, dt):
        before = self.model.n
        momentum, scale = self._gas_momentum()
        previous = self.momentum.copy()
        self._end_faces(dt)
        self._side_and_pump(dt)
        after, _ = self._gas_momentum()
        transferred = self.momentum - previous
        self.momentum_error += momentum - after - float(transferred.sum())
        self.momentum_scale = max(self.momentum_scale, scale, float(abs(self.momentum).sum()))
        self.model.transport += self.model.n - before

    def export(self, folder):
        columns = ['time_s', 'side', 'id', *self.fields, 'retained_particles',
                   'surface_total_heat_J', 'surface_total_charge_C', 'surface_total_axial_impulse_N_s']
        write_csv(folder / 'wall_history.csv', self.rows(), columns)

    def rows(self):
        from scipy.constants import elementary_charge

        model = self.model
        area = model.chamber.section_cm2
        for snap in model.snapshots:
            for i, name in enumerate(self.names):
                for j, ident in enumerate([s['id'] for s in model.states] + ['e']):
                    counts = dict(zip(self.fields, map(float, snap['wall_counts'][i, j])))
                    if not any(counts.values()):
                        continue
                    yield dict(time_s=snap['time_s'], side=name, id=ident, **counts,
                               retained_particles=float(snap['wall_counts'][i, j, 3] * area),
                               surface_total_heat_J=float(snap['wall_heat'][i] * area * 1e-7),
                               surface_total_charge_C=float(snap['wall_charge'][i] * area * elementary_charge),
                               surface_total_axial_impulse_N_s=float(snap['wall_momentum'][i] * area * 1e-5))
