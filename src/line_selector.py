"""Data-backed line chooser: no manual transition IDs or external lookup."""
import tkinter as tk
from tkinter import ttk
import numpy as np
from line_diagnostics import LineDiagnostics

RANKS={'Интенсивность линии':'emission','Поглощение (тонкий предел)':'absorption'}


class LineSelector(ttk.Frame):
    def __init__(self,parent,data,context,build):
        super().__init__(parent);self.data=data;self.context=context;self.build_callback=build;self.diagnostics=LineDiagnostics(data)
        self.rank=tk.StringVar(self,value='Интенсивность линии');self.count=tk.StringVar(self,value='5');self.search=tk.StringVar(self)
        ttk.Label(self,text='Все линии из сохранённого атомного банка',font=('Segoe UI',11,'bold')).pack(anchor='w',pady=(0,5))
        top=ttk.Frame(self);top.pack(fill='x')
        ttk.Combobox(top,textvariable=self.rank,values=list(RANKS),state='readonly',width=29).pack(side='left',fill='x',expand=True)
        ttk.Label(top,text='Число:').pack(side='left',padx=5);ttk.Spinbox(top,textvariable=self.count,from_=1,to=50,width=4).pack(side='left')
        ttk.Label(self,text='Поиск: элемент, длина волны, уровень или ID').pack(anchor='w',pady=(8,2));ttk.Entry(self,textvariable=self.search).pack(fill='x')
        frame=ttk.Frame(self);frame.pack(fill='both',expand=True,pady=6)
        self.tree=ttk.Treeview(frame,columns=('wave','intensity','absorption'),show='tree headings',selectmode='extended',height=11)
        self.tree.heading('#0',text='Линия / уровни');self.tree.column('#0',width=235,minwidth=150)
        for key,label,width in [('wave','λ, нм',80),('intensity','max I, Вт/(см²·ср)',145),('absorption','max Wтонк, нм',100)]:
            self.tree.heading(key,text=label);self.tree.column(key,width=width,anchor='e')
        vs=ttk.Scrollbar(frame,orient='vertical',command=self.tree.yview);hs=ttk.Scrollbar(frame,orient='horizontal',command=self.tree.xview)
        self.tree.configure(yscrollcommand=vs.set,xscrollcommand=hs.set);self.tree.grid(row=0,column=0,sticky='nsew');vs.grid(row=0,column=1,sticky='ns');hs.grid(row=1,column=0,sticky='ew');frame.rowconfigure(0,weight=1);frame.columnconfigure(0,weight=1)
        actions=ttk.Frame(self);actions.pack(fill='x')
        ttk.Button(actions,text='Выбрать N сильнейших',command=self.choose_top).pack(side='left');ttk.Button(actions,text='Снять выбор',command=lambda:self.tree.selection_remove(self.tree.selection())).pack(side='left',padx=5)
        ttk.Button(self,text='Построить интенсивность линии',command=lambda:self.build_callback('line_intensity')).pack(fill='x',pady=(5,0))
        plots=ttk.Frame(self);plots.pack(fill='x')
        plots.columnconfigure(0,weight=1);plots.columnconfigure(1,weight=1)
        for index,(label,key) in enumerate([('Объёмное излучение j','line_emission'),('Динамика поглощения','line_absorption'),('Профиль излучения','line_emission_profile'),('Профиль поглощения','line_absorption_profile')]):
            ttk.Button(plots,text=label,command=lambda k=key:self.build_callback(k)).grid(row=index//2,column=index%2,sticky='ew',padx=2,pady=(5,0))
        self.info=tk.StringVar(self);ttk.Label(self,textvariable=self.info,wraplength=550,justify='left').pack(anchor='w',pady=6)
        ttk.Label(self,text='I — интенсивность, интегрированная по всей линии, в оптически тонком пределе. По расстоянию I суммируется от 0 до x. Профиль Iλ строится для выбранных момента и ячейки, ширина определяется по T∥.',wraplength=550,justify='left').pack(anchor='w',pady=(3,6))
        self.tree.bind('<<TreeviewSelect>>',self.selection_info)
        for var in (self.search,self.rank):var.trace_add('write',lambda *_:self.refresh())
        self.refresh()

    @property
    def selected_ids(self):return list(self.tree.selection())

    def settings(self):
        try:count=int(self.count.get())
        except ValueError:raise ValueError('Число диагностических линий должно быть целым от 1 до 50.')
        if not 1<=count<=50:raise ValueError('Число диагностических линий: от 1 до 50.')
        return dict(line_ids=self.selected_ids,line_count=count,line_rank=RANKS[self.rank.get()])

    def selection_info(self,event=None):
        rows=[self.diagnostics.by_id[k] for k in self.selected_ids]
        note=f'Доступно линий: {len(self.diagnostics.lines)}; показано: {len(self.tree.get_children())}; выбрано: {len(rows)}.'
        if len(rows)==1:
            try:context=self.context()
            except ValueError as exc:self.info.set(str(exc));return
            row=rows[0];ti=context['time_index'];cell=context['cell'] if context['axis']=='time' else -1
            intensity=self.diagnostics.series(row,'intensity',cell)[ti]
            scope='весь слой' if cell<0 else f'ячейка {cell+1}'
            note+=f"\nI = {intensity:.6g} Вт/(см²·ср) · t={self.data['time_s'][ti]:.6g} с · {scope}."
            if not row['spontaneous_enabled']:note+='\nСпонтанный канал выключен в этом расчёте: излучение равно нулю.'
            elif intensity==0:note+='\nВерхний уровень в выбранном объёме в этот момент пуст.'
            note+=f"\nA={row['A_s']:.7g} с⁻¹ · {row['source']}"
        self.info.set(note)

    def refresh(self):
        selected=self.selected_ids;self.tree.delete(*self.tree.get_children())
        try:context=self.context()
        except ValueError as exc:self.info.set(str(exc));return
        query=self.search.get().strip().lower();kind=RANKS[self.rank.get()];rows=[]
        for line in self.diagnostics.lines:
            if query and query not in (line['label']+' '+line['id']).lower():continue
            wave=line['wavelength_nm']
            if context.get('wavelength_min') is not None and wave<context['wavelength_min']:continue
            if context.get('wavelength_max') is not None and wave>context['wavelength_max']:continue
            values=[]
            for mode in ('intensity','absorption'):
                v=self.diagnostics.series(line,mode,context['cell'],context['axis'],context['time_index'])
                if context['axis']=='time':
                    mask=np.ones(len(v),dtype=bool);times=self.data['time_s']
                    if context['time_min'] is not None:mask&=times>=context['time_min']
                    if context['time_max'] is not None:mask&=times<=context['time_max']
                    v=v[mask]
                values.append(float(v.max()) if len(v) else 0.)
            rows.append((line,values))
        rows.sort(key=lambda r:(-r[1][0 if kind=='emission' else 1],r[0]['id']))
        for line,value in rows:self.tree.insert('', 'end',iid=line['id'],text=line['label'],values=(f"{line['wavelength_nm']:.7g}",f'{value[0]:.5g}',f'{value[1]:.5g}'))
        retained=[k for k in selected if self.tree.exists(k)]
        if retained:self.tree.selection_set(retained)
        elif not selected:self.choose_top()
        self.selection_info()

    def choose_top(self):
        try:count=int(self.count.get())
        except ValueError:self.info.set('Число линий должно быть целым от 1 до 50.');return
        if not 1<=count<=50:self.info.set('Число линий: от 1 до 50.');return
        rows=self.tree.get_children();self.tree.selection_set(rows[:count]);self.selection_info()
