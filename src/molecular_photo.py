"""Branch-specific molecular photoabsorption in the shared radiation field."""
import math

import numpy as np

from atomic_database import HC_EV_CM
from chemistry_kernels import photon_products
from kinetic_backend import TypedList
from particle_kinetics import EV, GridOverflow

HC_EV_NM = HC_EV_CM * 1e7


class MolecularPhoto:
    def __init__(self, model):
        self.m = model
        self.rows = []
        self.participants = set()
        self.groups = {}
        self.energies = []
        m = model
        cfg = m.cfg.get('chemistry', {})
        if not cfg.get('enabled', m.cfg.get('schema') == 'MixtureKineticSlab-2.1'):
            return
        disabled = set(cfg.get('disabled_ids', [])) | set(m.process.get('disabled_ids', []))
        identifiers = set()
        for dataset in m.parameters.photons:
            path, doc = dataset.path, dataset.document
            if doc.get('schema') != 'MolecularPhoto-1' or doc.get('reviewed') is not True:
                raise ValueError('Неизвестный или непроверенный набор фотохимии: ' + str(path))
            if not set(doc['elements']) <= set(m.data.elements):
                continue
            tables = {}
            for raw in doc['reactions']:
                kind = raw['kind']; ident = raw['id']
                if kind not in ('molecular_photodissociation', 'molecular_photoionization'):
                    raise ValueError('Неизвестная молекулярная фотореакция: ' + kind)
                if not m.enabled(kind) or ident in disabled:
                    continue
                if ident in identifiers:
                    raise ValueError('Повтор id фотореакции: ' + ident)
                identifiers.add(ident)
                if sum(raw['products'].values()) != 2 or any(type(v) is not int or v < 1 for v in raw['products'].values()):
                    raise ValueError('Фотореакция должна давать две частицы: ' + ident)
                i = m.data.resolve(raw['initial'])
                names = [name for name, n in raw['products'].items() for _ in range(n)]
                products = [-1 if name == 'e' else m.data.resolve(name) for name in names]
                if names.count('e') != int(kind == 'molecular_photoionization') or not m.states[i].get('molecular'):
                    raise ValueError('Неверные участники молекулярной фотореакции: ' + ident)
                threshold = sum(m.internal[j] for j in products if j >= 0) - m.internal[i]
                if threshold <= 0:
                    raise ValueError('Нужен положительный порог молекулярной фотореакции: ' + ident)
                table = raw['table']
                if table not in tables:
                    tables[table] = dataset.table(table)
                bounds = raw.get('wavelength_interval_nm', [0., math.inf])
                tab = np.array([(float(row['wavelength_nm']), float(row[raw['column']])) for row in tables[table]])
                tab = tab[(tab[:, 0] >= bounds[0]) & (tab[:, 0] <= bounds[1])]
                if len(tab) < 2 or np.any(np.diff(tab[:, 0]) <= 0) or np.any(tab[:, 0] <= 0) or np.any(tab[:, 1] < 0) or not np.all(np.isfinite(tab)):
                    raise ValueError('Неверная таблица молекулярной фотохимии: ' + ident)
                e = HC_EV_NM / tab[::-1, 0]
                self.energies.extend([np.nextafter(e[0], 0.), *e, np.nextafter(e[-1], math.inf),
                                      np.nextafter(threshold, 0.), threshold])
                self.rows.append(dict(raw, i=i, product_indices=products, threshold=threshold,
                                      e=e, cross=tab[::-1, 1], file=str(path), embedded=dataset.tables is not None))

    def bind(self):
        m = self.m
        for r in self.rows:
            i = r['i']; prod = r['product_indices']; heavy = [j for j in prod if j >= 0]
            right = {}
            for j in prod:
                name = m.states[j]['id'] if j >= 0 else 'e'
                right[name] = right.get(name, 0) + 1
            k = m.add(r['id'], i, heavy[0], r['kind'], r['source'],
                      reactants={m.states[i]['id']: 1, 'photon': 1}, products=right, chemistry=True)
            sigma = np.interp(m.energy, r['e'], r['cross'], left=0., right=0.)
            sigma[m.energy < r['threshold']] = 0.
            r.update(k=k, sigma=sigma, grids=[m.ge if j < 0 else m.gh[m.states[j]['element']] for j in prod])
            self.groups.setdefault(i, []).append(r)
            self.participants.update([i, *heavy])
        angles, weights = np.polynomial.legendre.leggauss(4)
        self.quadrature = angles, weights / 2., np.arange(4) * (math.pi / 2.)

    def add_opacity(self, absorb, active):
        for r in self.rows:
            if active[r['i']] and all(j < 0 or active[j] for j in r['product_indices']):
                absorb[r['i']] += r['sigma']

    def photo_rates(self, psi):
        return [r['sigma'] * psi * self.m.w / (self.m.energy * EV) for r in self.rows]

    def fill_rates(self, psi, rates, energies):
        for r, terms in zip(self.rows, self.photo_rates(psi)):
            k = r['k']; rates[k] = terms.sum()
            if rates[k]:
                energies[k] = float(terms @ self.m.energy / rates[k])

    def check_coverage(self, z, psi):
        m = self.m
        if not self.rows:
            return
        photons = psi * m.w / (m.energy * EV)
        for r in self.rows:
            i = r['i']
            if not m.P[z, i].any():
                continue
            above = m.energy >= r['threshold']
            outside = above & ((m.energy < r['e'][0]) | (m.energy > r['e'][-1]))
            if photons[outside].sum() > m.selection.tolerance * max(float(photons[above].sum()), 1e-300):
                m.data_issues.add(r['id'] + ': occupied photon energies outside the supported channel table')
        m.model_notes.add('Molecular photo products: isotropic relative velocities and negligible photon recoil; spectral quadrature preserves photon counts and energy.')

    def evolve(self, z, dt, psi):
        m = self.m
        events = np.zeros(m.nr)
        if not self.rows:
            return events
        e = m.energy
        raw = {r['k']: terms for r, terms in zip(self.rows, self.photo_rates(psi))}
        gain_h = np.zeros_like(m.P[z]); gain_e = np.zeros_like(m.F[z])
        losses = {}
        work = 0.; projection = 0.; momentum = 0.
        for i, group in self.groups.items():
            parent = m.P[z, i]
            n = float(parent.sum())
            if not n:
                continue
            total = sum(float(raw[r['k']].sum()) for r in group)
            if total <= 0.:
                continue
            loss = -math.expm1(-total * dt)
            losses[i] = loss
            g = m.gh[m.states[i]['element']]
            momentum -= float((parent * g.vz).sum()) * g.mass * loss
            for r in group:
                rate = raw[r['k']]
                used = np.flatnonzero(rate > 0)
                if not len(used):
                    continue
                # A broad spectrum can have thousands of nodes; each group
                # retains its exact photon number and first energy moment.
                groups = np.array_split(used, min(len(used), 24))
                weights = np.array([rate[ix].sum() for ix in groups])
                energies = np.array([float(rate[ix] @ e[ix]) for ix in groups]) / weights
                weights *= loss / total
                count = n * weights.sum()
                energy = n * float(weights @ energies)
                grids = r['grids']
                projected, forbidden, overflow = photon_products(
                    parent.ravel(), g.mass, g.vz.ravel(), g.vperp.ravel(), weights, energies,
                    -r['threshold'], np.array([a.mass for a in grids]),
                    TypedList([a.e for a in grids]), TypedList([a.mu for a in grids]), *self.quadrature)
                if forbidden > count * 1e-12:
                    raise ValueError('Кинематически запрещённая фотореакция: ' + r['id'])
                if overflow > count * 1e-12:
                    raise GridOverflow(r['id'] + ': расширьте фазовую сетку продуктов')
                events[r['k']] = count
                work += energy
                deposited = 0.
                for row, j, a in zip(projected, r['product_indices'], grids):
                    packet = row[:np.prod(a.shape)].reshape(a.shape)
                    if j < 0:
                        gain_e += packet
                    else:
                        gain_h[j] += packet
                    deposited += float((packet * a.e[:, None]).sum())
                    momentum += float((packet * a.vz).sum()) * a.mass
                incoming = float((parent * g.e[:, None]).sum()) * weights.sum()
                projection += deposited - (incoming + energy - count * r['threshold'])
        for i, loss in losses.items():
            m.P[z, i] *= 1. - loss
        m.P[z] += gain_h
        m.F[z] += gain_e
        m.photon_work += work * EV * m.dz
        m.projection_error += projection * EV * m.dz
        m.chemical_momentum_error += momentum * m.dz
        return events
