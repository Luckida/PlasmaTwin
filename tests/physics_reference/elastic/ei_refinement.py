from pathlib import Path
src=Path(__file__).with_name('test_elastic.py')
exec(src.read_text().split('outrows=[]; summary={}')[0])
import tests_mixture
tests_mixture.ROOT=D
from tests_mixture import build,config
rows=[]
for count in [1,10,100]:
    q=config()
    q['collisions'].update(ei_binary=True,relative_azimuth_points=4,scattering_azimuth_points=4)
    m=build(q); j=next(i for i,s in enumerate(m.states) if s['id']=='H1')
    m.P[:]=0; m.F[:]=0
    g,ge=m.gh['H'],m.ge
    h=shape(None,g,.1,1e5)+.2*shape(None,g,.07,-1e5);h*=1e7/h.sum()
    el=shape(None,ge,1.,2e7);el*=1e7/el.sum()
    m.P[0,j]=h;m.F[0]=el
    before=moments(h,g)+moments(el,ge)
    for k in range(count):m._binary(0,1e-6/count)
    e1,h1=moments(m.F[0],ge),moments(m.P[0,j],g)
    p_transfer=e1[2]-moments(el,ge)[2]
    en_transfer=e1[1]-moments(el,ge)[1]
    err=(e1+h1-before)/before
    rows.append(dict(steps=count,dt_s=1e-6/count,total_time_s=1e-6,number_signed_rel=err[0],energy_signed_rel=err[1],momentum_signed_rel=err[2],momentum_residual_vs_e_transfer=abs(err[2]*before[2]/p_transfer),energy_residual_vs_e_transfer=abs(err[1]*before[1]/en_transfer)))
with (D/'ei_fixed_time_refinement.csv').open('w',newline='') as h:
    csvw=csv.DictWriter(h,fieldnames=rows[0]);csvw.writeheader();csvw.writerows(rows)
print(rows)
