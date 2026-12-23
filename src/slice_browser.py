"""Interactive inspection of exported t/x slices without recalculating the model."""
from pathlib import Path
import csv
import json
import numpy as np
from result_slices import ROOT_NAME, SPACE, MARKER, long_path


def load_map(root, category, column=0, indices=()):
    root=long_path(root);path=root/category['path']/SPACE
    grid=np.loadtxt(root/'time_grid.csv',delimiter=';',skiprows=1,encoding='utf-8-sig',ndmin=2)
    cells=np.loadtxt(root/'space_grid.csv',delimiter=';',skiprows=1,encoding='utf-8-sig',ndmin=2)
    times=grid[:,1];positions=cells[:,1];start=category.get('start_index',0)
    values=np.full((len(times)-start,len(positions)),np.nan)
    for a in range(start,len(times)):
        if category['format']=='csv':
            with (path/f't_{a:06d}.csv').open(encoding='utf-8-sig',newline='') as stream:
                rows=csv.reader(stream,delimiter=';');next(rows)
                for row in rows:
                    values[a-start,int(row[2])-1]=float(row[4+column]) if row[4+column] else np.nan
        else:
            with np.load(path/f't_{a:06d}.npz',allow_pickle=False) as store:
                values[a-start]=store['values'][(slice(None),*indices)]
    return times[start:],positions,values


def make_map(times, positions, values, label, scale='linear'):
    from matplotlib.figure import Figure
    from matplotlib.colors import LogNorm, SymLogNorm
    fig=Figure(figsize=(8,5),layout='constrained');ax=fig.add_subplot(111)
    z=np.ma.masked_invalid(values);norm=None
    if scale=='log':
        z=np.ma.masked_less_equal(z,0)
        if z.count():norm=LogNorm(vmin=float(z.min()),vmax=float(z.max()) if z.max()>z.min() else float(z.min())*1.01)
    elif scale=='symlog' and z.count():
        mx=float(np.max(abs(z)));norm=SymLogNorm(linthresh=max(mx*1e-4,1e-300),vmin=-mx or -1.,vmax=mx or 1.)
    # pcolormesh accepts non-uniform saved times, including exact source switches.
    if len(times)==1:
        # A single recorded time is a set of points, not a time interval.
        mesh=ax.scatter(positions,np.full_like(positions,times[0]),c=z[0],s=90,marker='s',norm=norm,cmap='viridis')
    elif len(positions)==1:
        x=positions[0];width=abs(x) if x else .5
        te=np.r_[times[0]-(times[1]-times[0])/2,(times[1:]+times[:-1])/2,times[-1]+(times[-1]-times[-2])/2]
        mesh=ax.pcolormesh([x-width,x+width],te,z,shading='flat',norm=norm,cmap='viridis')
        ax.set_xticks([x])
    else:mesh=ax.pcolormesh(positions,times,z,shading='nearest',norm=norm,cmap='viridis')
    fig.colorbar(mesh,ax=ax,label=label);ax.set(xlabel='Координата, см',ylabel='Время, с')
    if not z.count():ax.text(.5,.5,'Нет значений для выбранного масштаба',ha='center',va='center',transform=ax.transAxes)
    return fig


def open_slice_browser(parent, folder):
    import tkinter as tk
    from tkinter import ttk, messagebox, filedialog
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
    root=long_path(folder)/ROOT_NAME
    manifest=json.loads((root/MARKER).read_text(encoding='utf-8'))
    cats={c['path']:c for c in manifest['categories'] if c['format']=='npz' or (c['format']=='csv' and c['columns'])}
    # Replace numeric reaction folder names in selectors by the stable reaction ID.
    labels={}
    index=root/'топ5_реакций'/'index.csv'
    if index.is_file():
        with index.open(encoding='utf-8-sig',newline='') as stream:
            for r in csv.DictReader(stream,delimiter=';'):labels['топ5_реакций/'+r['folder']]='топ5_реакций / '+r['reaction']+' · '+r['folder'].rsplit(' — ',1)[-1]

    choices={labels.get(k,k):v for k,v in cats.items()}
    if not choices:raise ValueError('Нет завершённых пространственных категорий. См. Ошибки_категорий.txt')
    win=tk.Toplevel(parent);win.title('Развертки t × x');win.geometry('1100x780')
    panel=ttk.Frame(win,padding=10);panel.pack(fill='x');view=ttk.Frame(win);view.pack(fill='both',expand=True)
    cat=tk.StringVar(value=next(iter(choices)));scale=tk.StringVar(value='linear');selector=[];current={}
    ttk.Label(panel,text='Тип величины').pack(anchor='w');box=ttk.Combobox(panel,textvariable=cat,values=list(choices),state='readonly',width=100);box.pack(fill='x')
    sub=ttk.Frame(panel);sub.pack(fill='x',pady=6)
    def configure(*_):
        for widget in sub.winfo_children():widget.destroy()
        selector.clear();c=choices[cat.get()]
        if c['format']=='csv':
            vals=c['columns'];v=tk.StringVar(value=vals[0] if vals else '');ttk.Combobox(sub,textvariable=v,values=vals,state='readonly',width=95).pack(fill='x');selector.append((v,vals))
        else:
            with np.load(root/c['path']/SPACE/'t_000000.npz',allow_pickle=False) as store:
                for dim in c['dimensions'][2:]:
                    vals=[str(x) for x in store[dim]];v=tk.StringVar(value=vals[0]);ttk.Label(sub,text=dim).pack(side='left');ttk.Combobox(sub,textvariable=v,values=vals,state='readonly',width=18).pack(side='left',padx=5);selector.append((v,vals))
    def draw():
        try:
            c=choices[cat.get()];idx=[vals.index(v.get()) for v,vals in selector];label=selector[0][0].get() if c['format']=='csv' else c['unit']+' · '+', '.join(v.get() for v,_ in selector)
            t,x,z=load_map(root,c,idx[0] if c['format']=='csv' else 0,idx if c['format']=='npz' else ())
            fig=make_map(t,x,z,label,scale.get())
            for widget in view.winfo_children():widget.destroy()
            canvas=FigureCanvasTkAgg(fig,master=view);canvas.draw();canvas.get_tk_widget().pack(fill='both',expand=True);NavigationToolbar2Tk(canvas,view);current['figure']=fig
        except Exception as exc:messagebox.showerror('Развертка',str(exc),parent=win)
    def save():
        if 'figure' not in current:return
        p=filedialog.asksaveasfilename(parent=win,defaultextension='.png',filetypes=[('PNG','*.png')]);
        if p:current['figure'].savefig(p,dpi=200)
    bar=ttk.Frame(panel);bar.pack(fill='x');ttk.Label(bar,text='Цветовая шкала').pack(side='left');ttk.Combobox(bar,textvariable=scale,values=('linear','log','symlog'),state='readonly',width=12).pack(side='left',padx=6)
    ttk.Button(bar,text='Построить карту',command=draw).pack(side='left',padx=6);ttk.Button(bar,text='Сохранить PNG',command=save).pack(side='left')
    ttk.Label(panel,text='Каждая точка — исходное значение на сохранённой сетке. Вне области записи данных нет.').pack(anchor='w',pady=5)
    box.bind('<<ComboboxSelected>>',configure);configure()
    return win
