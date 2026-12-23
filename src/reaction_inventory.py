"""Human-readable inventory of registered or actually selected kinetic channels."""
from collections import Counter
from pathlib import Path
from atomic_core import SYMBOLS
from atomic_database import HC_EV_CM, ROOT, write_csv, write_json
from mixture_data import MixtureData
from reaction_data import equation, model_reaction_data
from reaction_parameters import read_json
from project_version import VERSION


CATALOG_FIELDS = (
    'id', 'equation', 'kind', 'elements', 'coefficient', 'interval', 'parameters',
    'file', 'dataset', 'source', 'status', 'version', 'note')
TARGETS = ('C','C+','O','O+','O-','CO','CO+','CO2','CO2+','O2','O2+',
           'CH+','OH','OH+','HCO+','HCO2+','LiCO2+','NaCO2+')
PARTNERS = ('H','He','Li','Na','C','O')


def _format_side(side, labels):
    return ' + '.join((f'{n} ' if n > 1 else '') + labels.get(s, s) for s, n in side.items())


def _equation(row, labels):
    return _format_side(row['reactants'], labels) + ' → ' + _format_side(row['products'], labels)


def _labels(bank):
    result = {s['id']: s['label'] for s in bank.states}
    result.update(e='e⁻', photon='hν')
    return result


def _rate_description(fits):
    if not fits:
        return '', '', ''
    if 'alpha_cm6_s' in fits[0]:
        alpha, units, law = 'alpha_cm6_s', 'см⁶/с', 'k₃(T)'
    else:
        alpha, units, law = 'alpha_cm3_s', 'см³/с', 'k(T)'
    if {row['model'] for row in fits} == {'tabulated_loglog'}:
        points = sorted(float(row['reference_T_K']) for row in fits)
        return law, f'{points[0]:.6g}–{points[-1]:.6g} K', f'{len(points)} узлов T, {units}'
    interval = ' | '.join(f"{row['Tmin_K']:g}–{row['Tmax_K']:g} K"
                          for row in (dict(f, Tmin_K=float(f['Tmin_K']), Tmax_K=float(f['Tmax_K'])) for f in fits))
    text = ' | '.join(
        f"{row['model']}: α={float(row[alpha]):.6g} {units}, β={float(row['beta']):.6g}, "
        f"γ={float(row['gamma_K']):.6g} K, Tref={row.get('reference_T_K') or 300} K"
        for row in fits)
    return law, interval, text


def _file(path, base):
    return path.relative_to(base).as_posix() if path.is_relative_to(base) else str(path)


def _resolve(bank, name, selectors=None):
    if name in ('e','e-','photon'):
        return 'e' if name == 'e-' else name
    if selectors and name in selectors:
        criteria = selectors[name]
        matches = [s['id'] for s in bank.states if all(s.get(k) == v for k, v in criteria.items())]
        if len(matches) == 1:
            return matches[0]
    try:
        return bank.states[bank.resolve(name)]['id']
    except (ValueError, KeyError):
        return name


def _sides(bank, row, selectors=None):
    sides = {}
    for side in ('reactants','products'):
        counts = Counter()
        for name, n in row[side].items():
            counts[_resolve(bank, name, selectors)] += n
        sides[side] = dict(counts)
    return sides


def _atomic_photo(bank, i, j):
    state = bank.states[i]
    element, charge, ident = state['element'], state['charge'], state['id']
    threshold = (bank.states[j]['energy_cm1'] - state['energy_cm1']) * HC_EV_CM
    doc = bank.parameters.element(bank.parameters.atomic_directory, element)
    atomic_photo = doc.get('atomic_photoionization', {}) if doc else {}
    tab = atomic_photo.get('level_sigma_excess_eV', {}).get(ident)
    if tab:
        interval = f"{threshold + tab['points'][0][0]:.6g}–{threshold + tab['points'][-1][0]:.6g} эВ"
        return tab['source'], interval, 'σ(hν)'
    if SYMBOLS.index(element) + 1 - charge == 1:
        return 'Coulomb dipole integral; https://dlmf.nist.gov/33.2', f'порог {threshold:.6g} эВ', 'σ(hν), кулоновская формула'
    if element == 'He' and charge == 0:
        return None
    fit = atomic_photo.get('ground_verner', {})
    coefficients = fit.get('by_charge', {}).get(str(charge)) if state.get('is_ground') else None
    if coefficients:
        end = threshold + coefficients[1] - coefficients[0]
        return fit['source'], f'{threshold:.6g}–{end:.6g} эВ', 'σ(hν), формула Verner'
    return None


def _bank(project, config=None):
    directory = project / 'data' / 'elements'
    if config is None:
        atomic = dict(species=[p.parent.name for p in sorted(directory.glob('*/atom.json'))], nmax=9)
    else:
        atomic = dict(config['atomic_data'])
    atomic.update(element_directory=str(directory), prepared_directory=str(directory), offline=True)
    chemistry = dict((config or {}).get('chemistry', {}))
    chemistry.update(enabled=True, directory=str(project / 'data' / 'reactions'))
    return MixtureData(dict(schema='MixtureKineticSlab-2.1', atomic_data=atomic, chemistry=chemistry), project)


def _atomic_rows(bank, rows):
    labels = _labels(bank)

    def add(row, element, coefficient, interval='', params='', status='По настройкам расчёта'):
        body = equation(bank.states, row)
        rows.setdefault(row['id'], dict(
            id=row['id'], equation=_equation(body, labels), kind=row['kind'], elements=element,
            coefficient=coefficient, interval=interval, parameters=params,
            file=f'data/elements/{element}/reactions.json', dataset='atomic',
            source=row['source'], status=status, version='2.8.8' if element == 'Na' else '2.8.7',
            note='Банк Na I поставляется локально с 2.8.8.' if element == 'Na' else ''))

    for (a, b, kind), table in bank.cross.items():
        element = bank.by[a]['element']
        ident = 'ION:' + a if kind == 'ionization' else 'CE:' + a + '->' + b
        add(dict(id=ident, kind=kind, i=bank.index[a], j=bank.index[b], source=bank.cross_source[a,b,kind]),
            element, 'σ(E)', f'{table[0,0]:.6g}–{table[-1,0]:.6g} эВ', f'{len(table)} узлов')
    for ident, (table, source, kind) in bank.elastic.items():
        i = bank.index[ident]
        element = bank.states[i]['element']
        reaction_id = 'ELASTIC:' + ident
        add(dict(id=reaction_id, kind=kind, i=i, j=i, source=source, chemistry=True,
                 reactants={ident:1,'e':1}, products={ident:1,'e':1}), element,
            'σ(E)', f'{table[0,0]:.6g}–{table[-1,0]:.6g} эВ', f'{len(table)} узлов', 'Оператор упругих столкновений')
    for line in bank.lines:
        low, high = bank.index[line['lower']], bank.index[line['upper']]
        element = bank.states[low]['element']
        two = line.get('spectral_kind') == 'two_photon'
        kinds = [('A:', 'two_photon' if two else 'spontaneous', high, low)]
        if not two and line.get('pump', True):
            kinds += [('PUMP:', 'photoexcitation', low, high), ('STIM:', 'stimulated_emission', high, low)]
        for prefix, kind, i, j in kinds:
            add(dict(id=prefix+line['id'],kind=kind,i=i,j=j,source=line['source']), element,
                'A, с⁻¹' if prefix=='A:' else 'из A и весов уровней',
                params=f"A={line['A_s']:.8g} с⁻¹, λ={line['wavelength_nm']:.9g} нм")
    for i,j in bank.parent_index.items():
        photo = _atomic_photo(bank,i,j)
        if photo is None:
            continue
        source, interval, coefficient = photo
        element, ident = bank.states[i]['element'], bank.states[i]['id']
        for prefix,kind,a,b in [('PI:','photoionization',i,j),('RR:','radiative_recombination',j,i),
                                ('SR:','stimulated_recombination',j,i)]:
            law = coefficient if prefix == 'PI:' else 'из σ(hν), соотношение Милна'
            add(dict(id=prefix+ident,kind=kind,i=a,j=b,source=source), element, law, interval)


def _particle_rows(bank, project, rows):
    labels = _labels(bank)
    coverage = []
    old = {r['id'] for path in (project/'data/reactions').glob('*/reactions.json')
           for r in read_json(path)['reactions']}
    for dataset in bank.parameters.particles:
        doc = dataset.document
        if not doc.get('reviewed'):
            continue
        for raw in doc['reactions']:
            ident = raw['id']
            reaction = dict(raw, **_sides(bank, raw, doc.get('selectors')))
            if raw.get('radiative'):
                reaction['products']['photon'] = 1
            law, interval, params = _rate_description(dataset.rates.get(raw.get('rate_id'), []))
            table = dataset.cross.get(raw.get('cross_section_id'))
            if table:
                minimum, maximum = (float(row['energy_eV']) for row in (table[0],table[-1]))
                law = 'σ(E)' + (' и ' + law if law else '')
                interval = f'{minimum:.6g}–{maximum:.6g} эВ' + (f' | {interval}' if interval else '')
                params = f'{len(table)} узлов σ' + (f' | {params}' if params else '')
            if raw.get('estimated'):
                status = 'Оценка, включается отдельно'
            elif raw.get('alternative_group'):
                status = 'Выбор набора ' + raw['alternative_group'] + ' = ' + raw['alternative']
            else:
                status = 'По настройкам расчёта'
            row = dict(id=ident,equation=_equation(reaction,labels),kind=raw['kind'],elements=' '.join(doc['elements']),
                       coefficient=law,interval=interval,parameters=params,file=_file(dataset.path,project),
                       dataset='particle',source=raw['source'],status=status,version='2.8.7' if ident in old else VERSION,
                       note=raw.get('model_note',''))
            if ident in rows:
                raise ValueError('Повтор в реестре реакций: ' + ident)
            rows[ident] = row
            coverage.append((reaction, row))
    for dataset in bank.parameters.photons:
        for raw in dataset.document['reactions']:
            reaction = dict(raw, **_sides(bank, dict(reactants={raw['initial']:1,'photon':1}, products=raw['products'])))
            lo, hi = raw['wavelength_interval_nm']
            rows[raw['id']] = dict(
                id=raw['id'],equation=_equation(reaction,labels),kind=raw['kind'],
                elements=' '.join(dataset.document['elements']),coefficient='σ(λ)',
                interval=f'{lo:g}–{hi:g} нм',parameters=raw['column'],file=_file(dataset.path,project),
                dataset='molecular_photo',source=raw['source'],status='По настройкам расчёта',version='2.8.7',
                note=raw.get('model_note',''))
    return coverage


def _carrier(bank, ident):
    state = bank.by.get(ident)
    if state is None:
        return ident, set()
    if state.get('molecular'):
        return ident, set(state['nuclei'])
    return state['element'] + '+' * state['charge'], {state['element']}


def _coverage_rows(bank, channels):
    for target in TARGETS:
        for partner in PARTNERS:
            ordinary, estimate, bath_only = [], [], []
            for reaction, row in channels:
                bath = _resolve(bank,reaction['third_body']) if reaction.get('third_body') else None
                incoming = list(Counter(reaction['reactants']).elements())
                for index, ident in enumerate(incoming):
                    if _carrier(bank, ident)[0] != target:
                        continue
                    other = [j for k,j in enumerate(incoming) if k != index and partner in _carrier(bank,j)[1]]
                    if other and all(j==bath for j in other):
                        bath_only.append(row['id'])
                    elif other:
                        (estimate if reaction.get('estimated') else ordinary).append(row['id'])
                    break
            yield dict(carrier=target, partner_element=partner,
                       registered=len(set(ordinary)), estimated_opt_in=len(set(estimate)), stabilizer_only=len(set(bath_only)),
                       ids=' | '.join(sorted(set(ordinary))), estimate_ids=' | '.join(sorted(set(estimate))),
                       stabilizer_ids=' | '.join(sorted(set(bath_only))),
                       status='Есть параметры' if ordinary else 'Только оценка' if estimate else 'Только третье тело' if bath_only else 'Нет канала в банке')


def _surface_catalogue():
    for ident, body, kind, field, elements, note in (
        ('WALL:QUENCH','A* + стенка → A + стенка + тепло','surface_quenching','quenching_probability',
         'H He Li Na C O','Продукт выбирается среди нейтральных основных состояний с теми же ядрами.'),
        ('WALL:NEUTRALIZE','ион + стенка → нейтральный продукт + стенка с переносом заряда','surface_neutralization',
         'neutralization_probability','H He Li Na C O','При отсутствии нейтрального продукта цилиндр учитывает удержание иона стенкой.'),
        ('WALL:O:O2','2 O → O₂','surface_recombination','recombination.O.probability','O',
         'На две поглощённые частицы возвращается одна O₂.'),
    ):
        yield dict(id=ident,equation=body,kind=kind,elements=elements,coefficient='вероятность на удар',
            interval='0–1',parameters=field,file='configs/twin_cylinder_CO2.json',dataset='surface',
            source='Задаётся для материала и температуры стенки',status='Если задана на поверхности',
            version='2.8.7',note=note)


def export_inventory(output, config_path=None, project=ROOT):
    output = Path(output)
    output.mkdir(parents=True,exist_ok=True)
    if config_path is not None:
        return _export_config(output, Path(config_path))
    project = Path(project).resolve()
    bank = _bank(project)
    rows = {}
    _atomic_rows(bank, rows)
    channels = _particle_rows(bank, project, rows)
    # Include the alternate fine-structure line and electron channel IDs
    # generated for the bundled He–Li preset.
    alt = project/'configs/mixture_He_Li_Dulitz2020.json'
    if alt.is_file():
        _atomic_rows(_bank(project, read_json(alt)), rows)
    rows.update((row['id'],row) for row in _surface_catalogue())
    write_csv(output/'registered_reactions.csv', rows.values(), CATALOG_FIELDS)
    write_csv(output/'C_O_partner_coverage.csv', _coverage_rows(bank, channels),
              ('carrier','partner_element','registered','estimated_opt_in','stabilizer_only','ids','estimate_ids','stabilizer_ids','status'))
    omissions = []
    for dataset in bank.parameters.particles:
        for item in dataset.omissions:
            omissions.append(dict(item,elements=' '.join(dataset.document['elements']),file=_file(dataset.path,project)))
    write_csv(output/'known_gaps.csv',omissions,('id','elements','reason','source','file'))
    result = dict(version=VERSION, entries=len(rows), by_type=dict(Counter(r['dataset'] for r in rows.values())),
                  particle_2_8_7=sum(r['version']=='2.8.7' for _,r in channels),
                  particle_added=sum(r['version']!= '2.8.7' for _,r in channels),
                  estimated_opt_in=sum(bool(reaction.get('estimated')) for reaction,_ in channels))
    write_json(output/'counts.json',result)
    return result


def _export_config(output, config_path):
    from mixture_kinetics import MixtureSlab

    config_path = config_path.resolve()
    model = MixtureSlab(read_json(config_path), config_path.parent)
    bank = model.data
    labels = _labels(bank)
    snapshot = model.snapshot(0.)
    active = model.selection.channel_mask()
    indices = {row['id']: k for k,row in enumerate(model.channels)}
    rows = []
    for entry in model_reaction_data(model):
        k = indices.get(entry['id'])
        kinetics = entry['kinetics']
        fits = kinetics.get('fits', [])
        _, interval, params = _rate_description(fits)
        if 'energy_interval_eV' in kinetics:
            lo,hi = kinetics['energy_interval_eV']
            interval = f'{lo:.6g}–{hi:.6g} эВ'
        if 'A_s' in kinetics:
            params = f"A={kinetics['A_s']:.8g} с⁻¹"
        rows.append(dict(
            id=entry['id'],equation=_equation(entry,labels),kind=entry['kind'],compiled=k is not None,
            active_basis=bool(active[k]) if k is not None else False,
            initial_max_events_cm3_s=float(snapshot['events'][:,k].max()) if k is not None else '',
            coefficient=kinetics.get('law',''),interval=interval,parameters=params,
            file=kinetics.get('file',''),source=entry['source'],status=entry['status'],
            note=kinetics.get('model_note','')))
    write_csv(output/'reactions_in_config.csv',rows,
              ('id','equation','kind','compiled','active_basis','initial_max_events_cm3_s','coefficient',
               'interval','parameters','file','source','status','note'))
    return dict(config=config_path.name,registered_for_elements=len(rows),compiled=model.nr,
                active_basis=int(active.sum()),initially_nonzero=sum(float(r['initial_max_events_cm3_s'] or 0.)>0 for r in rows))
