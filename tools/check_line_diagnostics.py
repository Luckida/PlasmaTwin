"""Reproducible real He 1083 nm and two-cell electron-temperature check."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
from mixture_kinetics import MixtureSlab
from line_diagnostics import LineDiagnostics,temperatures,KB,EV,C,AMU,H
from result_store import ResultData,FILE_STORE
from result_plots import PlotOptions,build_plots,save_pages
from project_version import VERSION


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--plots',action='store_true');args=parser.parse_args()
    cfg=json.loads((ROOT/'configs/gas_probe.json').read_text(encoding='utf-8'));cfg['atomic_data']['species']=['He']
    initial={'He':1e10,'HeI_2_3S':1e9,'He_0:L004':1e7,'He+':1e8}
    cfg['gas']['components']=[dict(species=k,density_cm3=v) for k,v in initial.items()];cfg['initial_cm3']=initial
    cfg['cells']=2;cfg['thickness_cm']=.01;cfg['level_selection']['mode']='all';cfg['chemistry']['enabled']=False
    cfg['processes']={key:False for key in ['electron_bound_bound','electron_ionization','spontaneous','two_photon','photo_bound_bound','photo_bound_free','radiative_recombination','stimulated_recombination']}
    cfg['processes'].update(spontaneous=True,photo_bound_free=True,disabled_ids=['A:RAD_HeI_2_3S__HeI_1_1S'])
    cfg['radiation'].update(enabled=False,scale=0.);cfg['spatial_sources']=[];cfg['probe']={'mode':'off'}
    cfg['electron_initial'].update(density_cm3=1e8,Te_eV=.8)
    cfg['cell_overrides']=[dict(initial_cm3=initial,electron_initial=dict(Te_eV=t,density_cm3=1e8,kind='maxwellian',match_moments=True)) for t in [.2,.8]]
    cfg['solver'].update(t_end_s=3e-10,max_step_s=3e-11,min_step_s=1e-18,samples=5)
    folder=ROOT/'outputs/study_diagnostic_lines'
    with threadpool_limits(limits=1):m=MixtureSlab(cfg,ROOT/'configs');m.solve();quality=m.export(folder)
    data=ResultData(folder);diag=LineDiagnostics(data);ident='A:A:He_0:L004:He_0:L002';line=diag.by_id[ident]
    before=hashlib.sha256((folder/FILE_STORE).read_bytes()).hexdigest();phase=m.P.copy();electrons=m.F.copy()
    profile=diag.profile(ident);wave=profile['wavelength_nm'];y=profile['emission_W_cm2_sr_nm'];maximum=int(np.argmax(y));half=float(y[maximum]/2)
    left=float(np.interp(half,y[:maximum+1],wave[:maximum+1]));right=float(np.interp(half,y[maximum:][::-1],wave[maximum:][::-1]));measured=right-left
    expected=2*np.sqrt(2*np.log(2))*line['wavelength_nm']/C*np.sqrt(KB*300./(4.002602*AMU))
    expected_radiance=float((diag.values(ident)[-1]*diag.dx).sum());actual=float(np.trapezoid(y,wave))
    t=temperatures(data)['mean']*KB/EV
    np.testing.assert_allclose(t[0],[.2,.8],rtol=1e-11,atol=0.)
    assert abs(actual/expected_radiance-1)<1e-7,'Wrong integrated Einstein radiance'
    assert abs(measured/expected-1)<.01,'Thermal profile width disagrees with independent Doppler FWHM'
    assert all((m.integral[:,k]==0).all() for k,r in enumerate(m.channels) if r['kind']=='photoionization'),'Nonionizing IR line created photoionization'
    pages=build_plots(data,PlotOptions(metrics=['line_emission','line_absorption','line_emission_profile','line_absorption_profile','temperature_heavy'],line_ids=[ident],levels=['He_0:L004','He_0:L002'],fontsize=17))
    pages+=build_plots(data,PlotOptions(metrics=['temperature_e'],axis='space',temperature_unit='eV',fontsize=17))
    if args.plots:save_pages(pages,folder/'example_plots',True)
    np.testing.assert_array_equal(m.P,phase);np.testing.assert_array_equal(m.F,electrons)
    assert hashlib.sha256((folder/FILE_STORE).read_bytes()).hexdigest()==before,'Postprocessing changed the NPZ'
    report=dict(version=VERSION,configuration=cfg,line_id=ident,wavelength_nm=line['wavelength_nm'],initial_electron_temperatures_eV=t[0].tolist(),final_electron_temperatures_eV=t[-1].tolist(),
        Doppler_FWHM_NIST_formula_nm=float(expected),measured_profile_FWHM_nm=measured,thermal_width_relative_difference=float(measured/expected-1),
        integrated_line_radiance_W_cm2_sr=actual,Einstein_radiance_W_cm2_sr=expected_radiance,relative_line_integral_difference=float(actual/expected_radiance-1),
        zero_photoionization=True,diagnostics_changed_distributions=False,old_store_compatibility='reaction_bank A and state energies; no new NPZ fields required',quality=quality,
        scope='Real He coefficients; optically thin thermal diagnostic reconstruction, no thick-line or non-Maxwellian-profile validation.')
    (ROOT/'validation').mkdir(exist_ok=True);(ROOT/'validation/diagnostic_lines_2_8_4.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(f"He {line['wavelength_nm']:.8g} nm: FWHM={measured:.8g} nm, Doppler reference={expected:.8g} nm; line integral relative error={actual/expected_radiance-1:.3g}")
    print('Initial/final electron temperatures, eV:',t[0].tolist(),t[-1].tolist())
    print('Diagnostic check passed; no distributions/NPZ changed and no artificial photoionization.')


if __name__=='__main__':main()
