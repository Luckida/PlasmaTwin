import json,pathlib,sys
d=pathlib.Path(__file__).parent.resolve()
r=pathlib.Path(sys.argv[1]).resolve() if len(sys.argv)>1 else d.parents[1]/'validation_source'/'exact'
c=json.loads((r/'configs/study_01_decay.json').read_text())
c['atomic_data'].update(species=['H','He'],local_tables=True,element_directory=str(r/'data/elements'),prepared_directory=str(r/'data/elements'),cache_directory=str(r/'cache/atomic_sources'))
c['chemistry'].update(directory=str(r/'data/reactions'),components_directory=str(r/'data/components'))
c['gas']['components']=[dict(species=s,density_cm3=n) for s,n in [('H_0:L006',1e7),('H_0:L009',1.3e7),('H_0:L003',1.2e8),('He_0:L002',2e8),('He_0:L004',1.4e7),('He_0:L009',7e6),('He_0:L006',6e6)]]
c['processes']['disabled_ids']=[]
c['solver'].update(t_end_s=2e-8,max_step_s=3e-11,samples=6)
c['probe']=dict(mode='flat',minimum_nm=475.,maximum_nm=1100.,points=501,path_cm=1.)
(d/'stage8_kinetic_config.json').write_text(json.dumps(c,indent=2))
