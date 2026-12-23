from pathlib import Path
import numpy as np
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).parent
O=P/'figures';O.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'axes.labelcolor':'#13354a','text.color':'#13354a','axes.edgecolor':'#b8c9d6','axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.22,'savefig.facecolor':'#F8FAFC','figure.facecolor':'#F8FAFC','axes.facecolor':'#F8FAFC','xtick.color':'#13354a','ytick.color':'#13354a'})
T='#007e7e'; R='#a73724'; B='#224a70'; G='#8093a2'
def load(rel):
    with (P/rel).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sel(rows,k,match):return [r for r in rows if r[k]==match]
def a(rows,k):return [float(r[k]) for r in rows]
def figure(name,sz=(8.55,4.6),nc=1):
    f,ax=plt.subplots(1,nc,figsize=sz,layout='constrained')
    def save():f.savefig(O/(name+'.png'),dpi=210);f.savefig(O/(name+'.pdf'));plt.close(f)
    return ax,save
def sem(ax,x,y,**kw):ax.semilogy(x,y,**kw)
rs=load('transport/transport.csv')
ax,save=figure('transport_error')
cells=[10,20,40,80]
sub=[r for r in rs if r['species']=='e' and float(r['energy_eV'])==1 and r['direction']=='1' and r['periodic']=='False' and r['pulse']=='False']
d=[100*max(abs(float(x['column'])-float(x['exact']))/1000 for x in sel(sub,'N',str(n))) for n in cells]
ax.plot(cells,d,'o-',color=T,label='Ошибка столбца в Vacuum')
ax.axhline(1,ls='--',color=R,label='Допуск 1%');ax.set(xlabel='Число ячеек вдоль слоя',ylabel='Макс. ошибка, % исходного столбца',xticks=cells,ylim=(0,8.5))
for x,y in zip(cells,d):ax.text(x,y+.22,f'{y:.2f}'.replace('.',','),ha='center')
ax.legend(frameon=False);save()
th=load('transport/thermal.csv')
ax,save=figure('thermal_grid')
selr=[r for r in th if r['species']=='e' and r['distribution']=='isotropic Maxwell' and float(r['tau'])==1.]
ax.plot(range(len(selr)),a(selr,'retained'),'o-',color=T,label='Расчёт на фазовой сетке')
ax.axhline(float(selr[0]['continuum_ref']),ls='--',color=B,label='Непрерывный эталон')
ax.set(xticks=range(len(selr)),xticklabels=[f"{r['ne']}×{r['nmu']}" for r in selr],xlabel='Узлы по энергии × углу',ylabel='Доля оставшихся частиц');ax.legend(frameon=False);save()
ax,save=figure('source_pulse')
r=sel(load('transport/pulse_history.csv'),'case','e_0.5_mono')
ax.plot(np.array(a(r,'t'))*1e6,a(r,'injected'),color=T,lw=3,label='Решатель')
ax.plot(np.array(a(r,'t'))*1e6,a(r,'injected_ref'),color=B,ls='--',lw=1.6,label='Интеграл входного потока')
ax.set(xlabel='Время, мкс',ylabel='Введённый столбец электронов, см⁻²');ax.set_xlim(0,0.65);ax.legend(frameon=False);save()
ax,save=figure('cascade')
r=sel(load('atomic/radiative_decay_timeseries.csv'),'case','H_3d_cascade')
for cap,m,ref,c in [('3d','model_upper','reference_upper',T),('2p','model_intermediate','reference_intermediate',R),('1s','model_ground','reference_ground',B)]:
    xx=np.array(a(r,'time_s'))*1e9
    ax.plot(xx,np.array(a(r,ref))/1e8,color=c,label=cap+' эталон')
    yy=np.array(a(r,m))/1e8
    ax.plot(xx[::4],yy[::4],'o',color=c,mfc='white',ms=4)
ax.set(xlabel='Время, нс',ylabel='Доля начальной населённости');ax.legend(frameon=False);save()
ax,save=figure('impact_grid',nc=2,sz=(9.,4.7))
r=load('atomic/electron_impact_grid_convergence.csv')
hh=[z for z in r if z['species']=='H' and z['process']=='excitation']
he=[z for z in r if z['species']=='He' and z['process']=='ionization' and float(z['beam_energy_eV'])==23.5]
for axis,L,ky,col,yl,title in [(ax[0],hh,'rate_relative_error_vs_continuous',T,'|Ошибка скорости|, %','H I, возбуждение 2p при 11,5 эВ'),(ax[1],he,'rate_model_cm3_s',R,'События, см⁻³ с⁻¹','He I, ионизация при 23,5 эВ')]:
    x=a(L,'energy_grid');y=np.abs(a(L,ky));y=y*100 if col==T else y
    axis.plot(np.arange(len(x)),y,'o-',color=col);axis.set(xticks=np.arange(len(x)),xticklabels=[str(int(v)) for v in x],xlabel='Узлы по энергии',ylabel=yl,title=title)
    axis.axhline(1 if col==T else 0,ls='--',color=B)
save()
ax,save=figure('chem_formation',nc=2,sz=(9.,4.7))
r=sel(load('chemistry/H3_formation_dt0_reference.csv'),'state','H3+')
ax[0].plot(np.array(a(r,'t_s'))*1e3,np.array(a(r,'reference_cm3'))/1e7,color=B,label='Эталон')
ax[0].plot(np.array(a(r,'t_s'))*1e3,np.array(a(r,'calculated_cm3'))/1e7,'o',mfc='white',color=T,label='Расчёт')
ax[0].set(xlabel='Время, мс',ylabel='n(H₃⁺), 10⁷ см⁻³');ax[0].legend(frameon=False)
r=[x for x in load('chemistry/chemistry_summary.csv') if x['case'].startswith('H3_formation_dt')]
ax[1].loglog([2.,1.,.5,.25],np.array(a(r,'max_reference_rel'))*100,'o-',color=T)
ax[1].set(xlabel='Максимальный шаг, мс',ylabel='Макс. ошибка эталона, %');ax[1].invert_xaxis()
save()
ax,save=figure('momentum')
r=load('elastic/ei_fixed_time_refinement.csv')
ax.semilogx(a(r,'dt_s'),np.abs(a(r,'momentum_signed_rel')),'o-',color=R,label='e–i, расчёт до 1 мкс')
ax.axhline(1e-6,ls='--',color=B,label='Допуск 10⁻⁶')
ax.set(xlabel='Временной шаг, с',ylabel='|Δpᶻ| / |pᶻ(0)|',ylim=(0,3.2e-6));ax.legend(frameon=False)
save()
ax,save=figure('field_kick')
r=load('fields/phase_kick_counterexample.csv')
ax.semilogx(a(r,'energy_points'),np.abs(a(r,'relative_momentum_error')),'o-',color=R,label='Ошибка pᶻ при проекции')
ax.axhline(1e-6,ls='--',color=B,label='Допуск 10⁻⁶');ax.set(xlabel='Узлы по энергии',ylabel='Относительная ошибка импульса')
ax.legend(frameon=False);save()
