"""Velocity-resolved two-body chemistry. cgs masses/velocities; energies eV.

Product angles are an explicitly isotropic closure, not differential data.
Jacobi coordinates conserve event energy and vector momentum before the
positive projection onto each species' own energy-angle grid.
"""
import math
import numpy as np
from kinetic_backend import njit,prange
from kinetic_kernels import put_phase
from particle_kinetics import EV


@njit(cache=True)
def geometry(za,pa,zb,pb,azimuths,ma,mb):
    relative=np.zeros((len(za),len(zb),len(azimuths)))
    for a in range(len(za)):
        for b in range(len(zb)):
            for c in range(len(azimuths)):
                x=pa[a]-pb[b]*math.cos(azimuths[c])
                y=-pb[b]*math.sin(azimuths[c]);z=za[a]-zb[b]
                relative[a,b,c]=.5*ma*mb/(ma+mb)*(x*x+y*y+z*z)/EV
    return relative


@njit(cache=True)
def deposit_products(out, amount, available, centre, masses, energies, mus,
                     scatter_mu, scatter_w, scatter_phi):
    """Jacobi partition for a dissociating parent or multi-fragment ionization.

    Equal energy per Jacobi coordinate and rotated quadratures are a closure
    for unmeasured correlated fragment momenta. Each draw conserves energy
    and vector momentum before projection.
    """
    size = len(masses)
    mass_sum = masses.sum()
    energy_share = max(available, 0.) / (size - 1)
    overflow = 0.
    for u in range(len(scatter_mu)):
        mu = scatter_mu[u]
        transverse = math.sqrt(max(0., 1. - mu * mu))
        weight = amount * scatter_w[u] / len(scatter_phi)
        for phi in scatter_phi:
            block_mass = mass_sum
            block_velocity = centre.copy()
            for j in range(size - 1, 0, -1):
                remaining = block_mass - masses[j]
                reduced = masses[j] * remaining / block_mass
                speed = math.sqrt(2 * EV * energy_share / reduced)
                angle = phi + (j - 1) * 2.399963229728653
                relative = np.empty(3)
                relative[0] = speed * transverse * math.cos(angle)
                relative[1] = speed * transverse * math.sin(angle)
                relative[2] = speed * mu * (1 if j % 2 else -1)
                velocity = block_velocity + remaining / block_mass * relative
                energy = .5 * masses[j] * np.dot(velocity, velocity) / EV
                if energy > energies[j][-1] * (1. + 1e-12):
                    overflow += weight
                put_phase(out[j], weight, energy, velocity[2], energies[j], mus[j], masses[j])
                block_velocity -= masses[j] / block_mass * relative
                block_mass = remaining
            energy = .5 * masses[0] * np.dot(block_velocity, block_velocity) / EV
            if energy > energies[0][-1] * (1. + 1e-12):
                overflow += weight
            put_phase(out[0], weight, energy, block_velocity[2], energies[0], mus[0], masses[0])
    return overflow


@njit(cache=True)
def photon_products(parent, parent_mass, vz, vperp, probabilities, energy, q,
                    masses, energies, mus, scatter_mu, scatter_w, scatter_phi):
    """Project two products after photon absorption, omitting photon recoil."""
    size = max(len(energies[0]) * len(mus[0]), len(energies[1]) * len(mus[1]))
    out = np.zeros((2, size))
    overflow = 0.
    forbidden = 0.
    mass_sum = masses.sum()
    velocity = np.zeros(3)
    for i in range(len(parent)):
        if not parent[i]:
            continue
        velocity[0] = vperp[i]
        velocity[2] = vz[i]
        momentum = parent_mass * velocity
        centre = momentum / mass_sum
        kinetic = .5 * parent_mass * np.dot(velocity, velocity) / EV
        rest = kinetic + q - .5 * np.dot(momentum, momentum) / mass_sum / EV
        for k in range(len(probabilities)):
            amount = parent[i] * probabilities[k]
            if not amount:
                continue
            available = rest + energy[k]
            if available < -1e-10:
                forbidden += amount
                continue
            overflow += deposit_products(out, amount, available, centre, masses, energies, mus,
                                         scatter_mu, scatter_w, scatter_phi)
    return out, forbidden, overflow


@njit(parallel=True,cache=True)
def products(fa,fb,ma,mb,za,pa,zb,pb,azimuths,kernel,dt,factor,q,
             masses,energies,mus,scatter_mu,scatter_w,scatter_phi,electron_release):
    """Return selective losses, products, events, forbidden and overflow counts.

    Two to five outgoing particles. For 3 products, first two form a Jacobi
    pair. The last particle takes min(release, available) eV of Jacobi energy;
    a negative release requests equal splitting (explicit closure).
    """
    nprod=len(masses);size=0
    for i in range(nprod):size=max(size,len(energies[i])*len(mus[i]))
    all_out=np.zeros((len(fa),nprod,size));la=np.zeros(len(fa));all_lb=np.zeros((len(fa),len(fb)))
    events=np.zeros(len(fa));forbidden=np.zeros(len(fa));overflow=np.zeros(len(fa))
    mass_sum=masses.sum()
    for a in prange(len(fa)):
        out=all_out[a];lb=all_lb[a]
        if fa[a]==0:continue
        for b in range(len(fb)):
            if fb[b]==0:continue
            for c in range(len(azimuths)):
                amount=fa[a]*fb[b]*kernel[a,b,c]*dt*factor/len(azimuths)
                if amount==0:continue
                va=np.empty(3);va[0]=pa[a];va[1]=0.;va[2]=za[a]
                vb=np.empty(3);vb[0]=pb[b]*math.cos(azimuths[c]);vb[1]=pb[b]*math.sin(azimuths[c]);vb[2]=zb[b]
                momentum=ma*va+mb*vb;centre=momentum/mass_sum
                kin=.5*(ma*np.dot(va,va)+mb*np.dot(vb,vb))/EV
                available=kin+q-.5*np.dot(momentum,momentum)/mass_sum/EV
                if available < -1e-10:
                    forbidden[a]+=amount;continue
                available=max(available,0.)
                la[a]+=amount;lb[b]+=amount;events[a]+=amount
                if nprod==2:
                    reduced=masses[0]*masses[1]/mass_sum
                    v=math.sqrt(2*available*EV/reduced)
                    for u in range(len(scatter_mu)):
                        transverse=math.sqrt(max(1-scatter_mu[u]**2,0.))
                        for phi in scatter_phi:
                            direction=np.empty(3);direction[0]=transverse*math.cos(phi);direction[1]=transverse*math.sin(phi);direction[2]=scatter_mu[u]
                            velocities=np.empty((2,3))
                            velocities[0]=centre+masses[1]/mass_sum*v*direction
                            velocities[1]=centre-masses[0]/mass_sum*v*direction
                            w=amount*scatter_w[u]/len(scatter_phi)
                            for j in range(2):
                                energy=.5*masses[j]*np.dot(velocities[j],velocities[j])/EV
                                if energy>energies[j][-1]*(1+1e-12):overflow[a]+=w
                                put_phase(out[j],w,energy,velocities[j,2],energies[j],mus[j],masses[j])
                elif nprod==3:
                    pair_mass=masses[0]+masses[1]
                    outer=min(electron_release,available) if electron_release>=0 else .5*available
                    inner=available-outer
                    vouter=math.sqrt(2*outer*EV/(pair_mass*masses[2]/mass_sum))
                    vinner=math.sqrt(2*inner*EV/(masses[0]*masses[1]/pair_mass))
                    for u in range(len(scatter_mu)):
                        transverse=math.sqrt(max(1-scatter_mu[u]**2,0.))
                        for phi in scatter_phi:
                            direction=np.empty(3);direction[0]=transverse*math.cos(phi);direction[1]=transverse*math.sin(phi);direction[2]=scatter_mu[u]
                            pair_centre=centre-masses[2]/mass_sum*vouter*direction
                            third=centre+pair_mass/mass_sum*vouter*direction
                            for v in range(len(scatter_mu)):
                                tr=math.sqrt(max(1-scatter_mu[v]**2,0.))
                                for beta in scatter_phi:
                                    internal=np.empty(3);internal[0]=tr*math.cos(beta);internal[1]=tr*math.sin(beta);internal[2]=scatter_mu[v]
                                    velocities=np.empty((3,3))
                                    velocities[0]=pair_centre+masses[1]/pair_mass*vinner*internal
                                    velocities[1]=pair_centre-masses[0]/pair_mass*vinner*internal
                                    velocities[2]=third
                                    w=amount*scatter_w[u]*scatter_w[v]/len(scatter_phi)**2
                                    for j in range(3):
                                        energy=.5*masses[j]*np.dot(velocities[j],velocities[j])/EV
                                        if energy>energies[j][-1]*(1+1e-12):overflow[a]+=w
                                        put_phase(out[j],w,energy,velocities[j,2],energies[j],mus[j],masses[j])
                else:
                    overflow[a] += deposit_products(out, amount, available, centre, masses, energies,
                                                     mus, scatter_mu, scatter_w, scatter_phi)
    return la,np.sum(all_lb,axis=0),np.sum(all_out,axis=0),events.sum(),forbidden.sum(),overflow.sum()


def _deposit_numpy(out, weight, velocity, ee, mu, mass):
    """Vectorized form of put_phase for independent incoming pairs."""
    energy = .5 * mass / EV * np.sum(velocity * velocity, axis=1)
    k = np.searchsorted(ee, energy).clip(1, len(ee) - 1) - 1
    a = np.clip((energy - ee[k]) / (ee[k + 1] - ee[k]), 0., 1.)
    vlo = np.sqrt(2 * ee[k] * EV / mass)
    vhi = np.sqrt(2 * ee[k + 1] * EV / mass)
    vz = velocity[:, 2]
    mlo = np.clip(vz / vlo, -1., 1.)
    mhi = np.divide(vz - (1. - a) * vlo * mlo, a * vhi, out=np.zeros_like(vz), where=a > 0)
    mhi = np.clip(mhi, -1., 1.)
    for b, cosine, w in ((k, mlo, weight * (1. - a)), (k + 1, mhi, weight * a)):
        j = np.searchsorted(mu, cosine).clip(1, len(mu) - 1) - 1
        f = (cosine - mu[j]) / (mu[j + 1] - mu[j])
        nodes = b * len(mu) + j
        out += np.bincount(nodes, w * (1. - f), minlength=len(out))
        out += np.bincount(nodes + 1, w * f, minlength=len(out))
    return float(weight[energy > ee[-1] * (1. + 1e-12)].sum())


def products_numpy(fa, fb, ma, mb, za, pa, zb, pb, azimuths, kernel, dt, factor, q,
                   masses, energies, mus, scatter_mu, scatter_w, scatter_phi, electron_release):
    """Same collision quadratures as products, vectorized over occupied pairs."""
    amounts = fa[:, None, None] * fb[None, :, None] * kernel * (dt * factor / len(azimuths))
    a, b, c = np.nonzero(amounts)
    amount = amounts[a, b, c]
    va = np.column_stack((pa[a], np.zeros(len(a)), za[a]))
    vb = np.column_stack((pb[b] * np.cos(azimuths[c]), pb[b] * np.sin(azimuths[c]), zb[b]))
    momentum = ma * va + mb * vb
    mass_sum = masses.sum()
    kin = .5 * (ma * np.sum(va * va, axis=1) + mb * np.sum(vb * vb, axis=1)) / EV
    available = kin + q - .5 * np.sum(momentum * momentum, axis=1) / mass_sum / EV
    good = available >= -1e-10
    forbidden = float(amount[~good].sum())
    centre = momentum[good] / mass_sum
    available = np.maximum(available[good], 0.)
    amount = amount[good]
    la = np.bincount(a[good], amount, minlength=len(fa))
    lb = np.bincount(b[good], amount, minlength=len(fb))
    out = np.zeros((len(masses), max(len(e) * len(mu) for e, mu in zip(energies, mus))))
    overflow = 0.
    if not len(amount):
        return la, lb, out, 0., forbidden, overflow

    def deposit(j, velocity, weight):
        return _deposit_numpy(out[j], weight, velocity, energies[j], mus[j], masses[j])

    def directions(angle_offset=0., zsign=1.):
        for u, angular_weight in zip(scatter_mu, scatter_w):
            tr = math.sqrt(max(0., 1. - u * u))
            for phi in scatter_phi:
                yield np.array([tr * math.cos(phi + angle_offset), tr * math.sin(phi + angle_offset), u * zsign]), angular_weight / len(scatter_phi)

    n = len(masses)
    if n == 2:
        speed = np.sqrt(2 * EV * available / (masses[0] * masses[1] / mass_sum))[:, None]
        for direction, aw in directions():
            relative = speed * direction
            w = amount * aw
            overflow += deposit(0, centre + masses[1] / mass_sum * relative, w)
            overflow += deposit(1, centre - masses[0] / mass_sum * relative, w)
    elif n == 3:
        pair_mass = masses[0] + masses[1]
        outer = np.minimum(electron_release, available) if electron_release >= 0. else .5 * available
        vouter = np.sqrt(2 * EV * outer / (pair_mass * masses[2] / mass_sum))[:, None]
        vinner = np.sqrt(2 * EV * (available - outer) / (masses[0] * masses[1] / pair_mass))[:, None]
        for direction, aw in directions():
            relative = vouter * direction
            pair_centre = centre - masses[2] / mass_sum * relative
            overflow += deposit(2, centre + pair_mass / mass_sum * relative, amount * aw)
            for inner, bw in directions():
                relative_inner = vinner * inner
                w = amount * aw * bw
                overflow += deposit(0, pair_centre + masses[1] / pair_mass * relative_inner, w)
                overflow += deposit(1, pair_centre - masses[0] / pair_mass * relative_inner, w)
    else:
        # Rotated Jacobi draws as in deposit_products. Do not multiply the
        # number of directions by itself for each additional fragment.
        angle_directions = list(zip(*(directions((j - 1) * 2.399963229728653, 1. if j % 2 else -1.)
                                      for j in range(n - 1, 0, -1))))
        for axes in angle_directions:
            w = amount * axes[0][1]
            block_mass = mass_sum
            block_velocity = centre
            for j, (direction, _) in zip(range(n - 1, 0, -1), axes):
                remaining = block_mass - masses[j]
                speed = np.sqrt(2 * EV * available / ((n - 1) * (masses[j] * remaining / block_mass)))[:, None]
                relative = speed * direction
                overflow += deposit(j, block_velocity + remaining / block_mass * relative, w)
                block_velocity = block_velocity - masses[j] / block_mass * relative
                block_mass = remaining
            overflow += deposit(0, block_velocity, w)
    return la, lb, out, float(amount.sum()), forbidden, overflow
