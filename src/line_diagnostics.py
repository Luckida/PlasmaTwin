"""Passive line diagnostics from saved populations and kinetic moments.

No LTE populations are assumed and no diagnostic photons enter the solver.
Line profiles are thermal (Gaussian-moment) reconstructions, not a solution
for a non-Maxwellian line shape or an optically thick emergent spectrum.
"""
import numpy as np

C=2.99792458e10
H=6.62607015e-27
KB=1.380649e-16
EV=1.602176634e-12
AMU=1.66053906892e-24
ME=9.1093837139e-28
HC_EV_CM=1.2398419843320026e-4


def kinetic_moments(counts,energy,vz,mass):
    """Quadrature bin counts -> density, bulk speed, central temperatures K."""
    f=np.asarray(counts,dtype=float);energy=np.asarray(energy)[:,None];vz=np.asarray(vz)
    n=f.sum(axis=(-2,-1));occupied=n>0
    u=np.divide((f*vz).sum(axis=(-2,-1)),n,out=np.zeros_like(n),where=occupied)
    parallel=(f*(vz-u[...,None,None])**2).sum(axis=(-2,-1))*mass/KB
    perp=(f*np.maximum(2*energy*EV/mass-vz*vz,0.)).sum(axis=(-2,-1))*mass/(2*KB)
    tp=np.divide(parallel,n,out=np.full_like(n,np.nan),where=occupied)
    tt=np.divide(perp,n,out=np.full_like(n,np.nan),where=occupied)
    return dict(density=n,velocity=u,parallel=tp,perpendicular=tt,mean=(tp+2*tt)/3)


def temperatures(data,ident='e'):
    """Cache only small moment arrays; never change the saved distributions."""
    cache=getattr(data,'_diagnostic_temperatures',None)
    if cache is None:cache={};data._diagnostic_temperatures=cache
    if ident not in cache:
        if ident=='e':
            cache[ident]=kinetic_moments(data['electrons_cm3'],data['energy_eV'],data['electron_vz_cm_s'],ME)
        else:
            j=next(j for j,s in enumerate(data.states) if s['id']==ident);mass=float(data.states[j]['mass_u'])*AMU
            vz=np.sqrt(2*data['heavy_energy_eV'][:,None]*EV/mass)*data['heavy_mu'][None,:]
            cache[ident]=kinetic_moments(data['heavy_cm3'][:,:,j],data['heavy_energy_eV'],vz,mass)
    return cache[ident]


def mean_temperature(moment,component='mean',cell=-1):
    value=moment[component]
    if cell>=0:return value[:,cell]
    n=moment['density'];total=n.sum(axis=1)
    return np.divide((np.where(n>0,value,0.)*n).sum(axis=1),total,out=np.full_like(total,np.nan),where=total>0)


class LineDiagnostics:
    def __init__(self,data):
        self.data=data;self.states={s['id']:s for s in data.states};self.indices={s['id']:j for j,s in enumerate(data.states)}
        self.bank=data.meta.get('reaction_bank',data.reactions);self.active={r['id'] for r in data.reactions}
        pumps={r['id'] for r in self.bank if r['kind']=='photoexcitation'};self.lines=[];self.decay={}
        for row in self.bank:
            if row['kind'] not in ('spontaneous','two_photon'):continue
            upper=[name for name in row['reactants'] if name in self.states];lower=[name for name in row['products'] if name in self.states]
            A=float(row.get('kinetics',{}).get('A_s',0.))
            if len(upper)!=1 or len(lower)!=1 or not np.isfinite(A) or A<=0:continue
            up,lo=upper[0],lower[0];self.decay[up]=self.decay.get(up,0.)+A
            if row['kind']=='two_photon':continue
            a,b=self.states[lo],self.states[up]
            if a['element']!=b['element'] or a['charge']!=b['charge']:continue
            gap=(float(b['energy_cm1'])-float(a['energy_cm1']))*HC_EV_CM
            if gap<=0:continue
            nu=gap*EV/H;wave=C/nu*1e7
            caption=lambda s:s.get('display_label',s['label'])
            ident=row['id'];suffix=ident[2:] if ident.startswith('A:') else ident
            self.lines.append(dict(id=ident,lower=lo,upper=up,A_s=A,nu_Hz=nu,wavelength_nm=wave,
                species=a['species'],label=f"{a['species']} · {wave:.7g} нм · {caption(b)} → {caption(a)}",
                spontaneous_enabled=ident in self.active,absorption_available=('PUMP:'+suffix) in pumps,source=row.get('source','')))
        self.by_id={r['id']:r for r in self.lines};self._values={}
        length=float(data.meta.get('config',{}).get('thickness_cm',1.))
        self.dx=length/len(data['position_cm'])

    def values(self,line,kind='emission'):
        """j_line [W cm^-3 sr^-1] or thin EW per length [nm cm^-1]."""
        if isinstance(line,str):line=self.by_id[line]
        key=(line['id'],kind)
        if key not in self._values:
            lo=self.indices[line['lower']];up=self.indices[line['upper']];n=self.data['n_cm3'];nu=line['nu_Hz'];A=line['A_s']
            if kind=='emission':v=n[:,:,up]*A*H*nu/(4*np.pi)*1e-7*line['spontaneous_enabled']
            elif kind=='absorption':
                ratio=float(self.states[line['upper']]['g'])/float(self.states[line['lower']]['g'])
                v=(ratio*n[:,:,lo]-n[:,:,up])*A*(C/nu)**2/(8*np.pi)*C/nu**2*1e7*line['absorption_available']
            else:raise ValueError('Ранжирование линий: emission или absorption.')
            self._values[key]=v
        return self._values[key]

    def series(self,line,kind='emission',cell=-1,axis='time',time_index=-1):
        if kind=='intensity':
            # Integrated, optically thin radiance [W cm^-2 sr^-1].
            contributions=self.values(line)*self.dx
            if axis=='space':return np.r_[0.,np.cumsum(contributions[time_index])]
            return contributions[:,cell] if cell>=0 else contributions.sum(axis=1)
        v=self.values(line,kind)
        if axis=='space':return v[time_index]*(self.dx if kind=='absorption' else 1.)
        if cell>=0:return v[:,cell]*(self.dx if kind=='absorption' else 1.)
        return v.sum(axis=1)*self.dx if kind=='absorption' else v.mean(axis=1)

    def ranked(self,kind='emission',count=5,cell=-1,axis='time',time_index=-1,wavelength_min=None,wavelength_max=None,time_min=None,time_max=None):
        times=self.data['time_s'];mask=np.ones(len(times),dtype=bool)
        if time_min is not None:mask&=times>=time_min
        if time_max is not None:mask&=times<=time_max
        candidates=[]
        for line in self.lines:
            wave=line['wavelength_nm']
            if wavelength_min is not None and wave<wavelength_min:continue
            if wavelength_max is not None and wave>wavelength_max:continue
            value=self.series(line,kind,cell,axis,time_index)
            if axis=='time':value=value[mask]
            score=float(np.max(value)) if len(value) else 0.
            candidates.append((score,line['id']))
        candidates.sort(key=lambda row:(-row[0],row[1]))
        return [ident for score,ident in candidates if score>0][:count]

    def profile(self,ident,time_index=-1,cell=-1):
        """Isolated thermal Voigt; +x observation, positive u gives blueshift.

        Returns thin line radiance and weak-probe absorption, per wavelength.
        Absorption includes stimulated emission; it can be negative (gain).
        Natural width uses the sum of all known radiative A of both levels.
        """
        from mixture_kinetics import isolated_line_profile,LINE_WING_WIDTHS
        line=self.by_id[ident];nu0=line['nu_Hz'];up=line['upper'];lo=line['lower']
        mass=float(self.states[up]['mass_u'])*AMU;mom={s:temperatures(self.data,s) for s in (lo,up)}
        fallback=float(self.data.meta.get('config',{}).get('radiation',{}).get('Tn_K',300.))
        cells=range(len(self.data['position_cm'])) if cell<0 else [cell]
        gamma=(self.decay.get(up,0.)+self.decay.get(lo,0.))/(4*np.pi)
        components=[];nodes=[];display=[]
        for z in cells:
            for name in (lo,up):
                t=float(mom[name]['parallel'][time_index,z]);u=float(mom[name]['velocity'][time_index,z])
                if not np.isfinite(t):t=fallback
                if abs(u)>=.1*C:raise ValueError('Тепловой профиль линии требует нерелятивистских скоростей |u|<0.1c.')
                center=nu0*(1+u/C);sigma=nu0/C*np.sqrt(KB*max(t,0.)/mass);width=max(sigma,gamma)
                offsets=np.r_[-np.geomspace(6,LINE_WING_WIDTHS,61)[::-1],np.linspace(-6,6,301),np.geomspace(6,LINE_WING_WIDTHS,61),[-LINE_WING_WIDTHS*(1+1e-6),LINE_WING_WIDTHS*(1+1e-6)]]
                nodes.append(center+offsets*width);display.extend([center-6*width,center+6*width])
                components.append((z,name,center,sigma,t))
        nu=np.unique(np.concatenate(nodes));nu=nu[nu>0];tau=np.zeros_like(nu);jnu=np.zeros_like(nu)
        ratio=float(self.states[up]['g'])/float(self.states[lo]['g']);coefficient=line['A_s']*(C/nu0)**2/(8*np.pi)
        population=self.data['n_cm3'][time_index]
        for z,name,center,sigma,_ in components:
            phi=isolated_line_profile(nu*H/EV,center*H/EV,sigma,gamma)
            area=float(np.trapezoid(phi,nu))
            if area<=0:raise ValueError('Сетка диагностического профиля не разрешает линию.')
            phi/=area;density=population[z,self.indices[name]]
            if name==up:jnu+=density*line['A_s']*H*nu0/(4*np.pi)*1e-7*phi*self.dx*line['spontaneous_enabled']
            tau+=coefficient*density*(ratio if name==lo else -1.)*phi*self.dx*line['absorption_available']
        if np.any(tau<-700):raise ValueError('Усиление exp(-τ) вне диапазона: слабый пробный свет неприменим.')
        order=np.arange(len(nu)-1,-1,-1);wave=C/nu[order]*1e7;jac=C/(wave*1e-7)**2*1e-7
        doppler=[2*np.sqrt(2*np.log(2))*line['wavelength_nm']/C*np.sqrt(KB*t/mass) for _,_,_,_,t in components]
        return dict(wavelength_nm=wave,emission_W_cm2_sr_nm=jnu[order]*jac,absorption_percent=-100*np.expm1(-tau[order]),tau=tau[order],
            display_limits_nm=(C/max(display)*1e7,C/max(min(display),np.finfo(float).tiny)*1e7),
            doppler_FWHM_min_nm=float(min(doppler)),doppler_FWHM_max_nm=float(max(doppler)),
            temperature_parallel_min_K=float(min(t for *_,t in components)),temperature_parallel_max_K=float(max(t for *_,t in components)),
            natural_HWHM_Hz=gamma)
