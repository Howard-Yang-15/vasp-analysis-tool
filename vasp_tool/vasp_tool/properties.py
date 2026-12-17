"""FR-02-4：總能量、晶格常數（與原子數）的擷取；能隙取自能帶結構分析的結果（bandstructure.py）。

每個性質都記錄來源檔與依據；不同計算階段（根目錄 / ele / ion）的結果不會被
默默混用：若性質取自不同階段，或不同階段的數值互相矛盾，會寫入 notes。
"""

import csv
import xml.etree.ElementTree as ET

from . import STATUS_FAILED, STATUS_PARTIAL, STATUS_SUCCESS
from . import bandstructure, parsers, reports
from .discovery import ELE_NAMES, ION_NAMES, find_stage_dir

ANALYSIS_NAME = 'properties'
DEFAULT_STAGE_PRIORITY = ('root', 'ele', 'ion')
TOLERANCE = {'total_energy_ev': 1e-4, 'lattice': 1e-4}

CSV_COLUMNS = ['material', 'calculation_id', 'folder_path', 'functional', 'condition',
               'total_energy_ev', 'atom_count', 'total_energy_per_atom_ev', 'band_gap_ev',
               'lattice_a_angstrom', 'lattice_b_angstrom', 'lattice_c_angstrom',
               'lattice_alpha_deg', 'lattice_beta_deg', 'lattice_gamma_deg', 'status']


def stage_dirs(calc, priority=DEFAULT_STAGE_PRIORITY):
    """依優先順序回傳 [(階段名, 資料夾)]，只含實際存在者。"""
    found = []
    for stage in priority:
        if stage == 'root':
            found.append((stage, calc.path))
        elif stage == 'ele':
            d = find_stage_dir(calc.path, ELE_NAMES)
            if d:
                found.append((stage, d))
        elif stage == 'ion':
            d = find_stage_dir(calc.path, ION_NAMES)
            if d:
                found.append((stage, d))
    return found


def read_settings(calc):
    """讀取實際參數（INCAR / OUTCAR）。路徑名稱不代表已驗證參數，故另外讀取。"""
    settings = {}
    for _stage, directory in stage_dirs(calc):
        incar = directory / 'INCAR'
        if incar.is_file():
            try:
                parsed = parsers.parse_incar(incar)
            except OSError:
                continue
            for key in ('ENCUT', 'GGA', 'METAGGA', 'LHFCALC', 'ISPIN'):
                if key in parsed:
                    settings.setdefault('{}({})'.format(key, directory.name if directory != calc.path else '.'),
                                        parsed[key])
        outcar = directory / 'OUTCAR'
        if outcar.is_file():
            try:
                info = parsers.scan_outcar(outcar)
            except OSError:
                continue
            if info['encut'] is not None:
                settings.setdefault('ENCUT[OUTCAR]({})'.format(directory.name if directory != calc.path else '.'),
                                    '{:g}'.format(info['encut']))
    return settings


def _stage_data(stage, directory, errors):
    """解析單一階段目錄中所有可用來源。回傳各性質的候選值與來源說明。"""
    cand = {'energy': [], 'atoms': [], 'lattice': []}
    root = None
    xml_path = directory / 'vasprun.xml'
    if xml_path.is_file():
        try:
            root = parsers.read_vasprun(xml_path)
        except (ET.ParseError, OSError, ValueError) as error:
            errors.append('{}/vasprun.xml 無法解析：{}'.format(stage, error))
    label = lambda name, detail: '{}（{}）'.format((directory / name), detail)  # noqa: E731

    if root is not None:
        v = parsers.xml_total_energy(root)
        if v is not None:
            cand['energy'].append((v, label('vasprun.xml', 'e_fr_energy，最後一個 calculation')))
        n = parsers.xml_atom_count(root)
        if n is not None:
            cand['atoms'].append((n, label('vasprun.xml', 'atominfo')))
        basis = parsers.xml_final_basis(root)
        if basis:
            cand['lattice'].append((parsers.lattice_parameters(basis),
                                    label('vasprun.xml', '最終結構 finalpos')))

    outcar = directory / 'OUTCAR'
    if outcar.is_file():
        try:
            info = parsers.scan_outcar(outcar)
        except OSError as error:
            errors.append('{}/OUTCAR 無法讀取：{}'.format(stage, error))
            info = None
        if info is not None:
            tag = 'free energy TOTEN' + ('' if info['completed'] else '；OUTCAR 未見正常結束標記')
            if info['toten'] is not None:
                cand['energy'].append((info['toten'], label('OUTCAR', tag + '，最後一個有效值')))
            if info['nions'] is not None:
                cand['atoms'].append((info['nions'], label('OUTCAR', 'NIONS')))

    contcar = directory / 'CONTCAR'
    if contcar.is_file():
        try:
            poscar = parsers.parse_poscar(contcar)
            cand['lattice'].append((parsers.lattice_parameters(poscar['basis']),
                                    label('CONTCAR', '最終結構')))
            if poscar['atom_count']:
                cand['atoms'].append((poscar['atom_count'], label('CONTCAR', '原子數')))
        except (OSError, ValueError, IndexError, ZeroDivisionError) as error:
            errors.append('{}/CONTCAR 無法解析：{}'.format(stage, error))
    # 同階段內優先順序：CONTCAR 的晶格優先於 vasprun（規格「CONTCAR 或 vasprun.xml」）
    cand['lattice'].sort(key=lambda item: 0 if 'CONTCAR' in item[1] else 1)
    return cand


def _differs(kind, a, b):
    if kind == 'lattice':
        return any(abs(a[k] - b[k]) > TOLERANCE['lattice'] for k in a)
    if kind == 'atoms':
        return a != b
    return abs(a - b) > TOLERANCE['total_energy_ev']


def extract_properties(calc, stage_priority=DEFAULT_STAGE_PRIORITY):
    """擷取單一計算的材料性質；缺失欄位標記為 None，不影響其他欄位。"""
    errors, notes = [], []
    stages = stage_dirs(calc, stage_priority)
    per_stage = [(stage, d, _stage_data(stage, d, errors)) for stage, d in stages]

    data = {'material': calc.material, 'calculation_id': calc.calc_id,
            'folder_path': str(calc.path), 'functional': calc.functional,
            'condition': calc.condition,
            'total_energy_ev': None, 'atom_count': None, 'band_gap_ev': None,
            'band_gap_info': None, 'lattice_parameters': None,
            'sources': {}, 'notes': notes, 'errors': errors}

    used_stages = set()
    plan = (('energy', 'total_energy_ev', '總能量'), ('atoms', 'atom_count', '原子數'),
            ('lattice', 'lattice_parameters', '晶格常數'))
    for kind, field, title in plan:
        chosen = None
        for stage, _d, cand in per_stage:
            options = cand[kind]
            if not options:
                continue
            if chosen is None:
                chosen = (stage, options[0])
                continue
            # 之後的階段/來源只用於一致性檢查
            ref_stage, (ref_val, ref_src) = chosen
            if _differs('total_energy_ev' if kind == 'energy' else kind,
                        ref_val, options[0][0]):
                notes.append('{}在不同階段的數值不同（採用 {} 階段，另有 {} 階段的結果未採用；'
                             '不同計算階段不會混用）。'.format(title, ref_stage, stage))
        if chosen is None:
            continue
        stage, (value, source) = chosen
        used_stages.add(stage)
        if kind == 'energy':
            data['total_energy_ev'] = value
            data['sources']['total_energy_ev'] = source
        elif kind == 'atoms':
            data['atom_count'] = value
            data['sources']['atom_count'] = source
        else:
            data['lattice_parameters'] = value
            data['sources']['lattice_parameters'] = source

    # 能隙不從 ele/ion 擷取，只採用能帶結構分析（bandstructure）的結果
    gap = bandstructure.load_band_gap(calc)
    if gap is not None:
        data['band_gap_ev'] = gap['gap']
        data['band_gap_info'] = gap
        data['sources']['band_gap_ev'] = '{}（能帶計算資料夾：{}；{}）'.format(
            gap['path'], gap['folder'], gap['method'])
    else:
        notes.append('能隙尚未擷取：需要 bandstructure 資料夾並先執行能帶結構分析。')

    # 同一階段內，同類型多來源互相矛盾時記錄
    for stage, _d, cand in per_stage:
        for kind, title in (('energy', '總能量'), ('lattice', '晶格常數')):
            opts = cand[kind]
            if len(opts) > 1:
                key = {'energy': 'total_energy_ev', 'lattice': 'lattice'}[kind]
                if _differs(key, opts[0][0], opts[1][0]):
                    notes.append('{} 階段內{}有互相矛盾的來源（{} vs {}），採用前者。'
                                 .format(stage, title, opts[0][1], opts[1][1]))
    if len(used_stages) > 1:
        notes.append('各性質取自不同計算階段：{}（詳見各項來源）。'.format('、'.join(sorted(used_stages))))
    if not stages:
        errors.append('沒有可讀取的資料夾。')

    wanted = [data['total_energy_ev'], data['lattice_parameters']]
    got = [x is not None for x in wanted]
    data['status'] = (STATUS_SUCCESS if all(got) else STATUS_PARTIAL if any(got) else STATUS_FAILED)
    if data['total_energy_ev'] is not None and data['atom_count']:
        data['total_energy_per_atom_ev'] = data['total_energy_ev'] / data['atom_count']
    else:
        data['total_energy_per_atom_ev'] = None
    return data


def analyze_properties(calc, stage_priority=DEFAULT_STAGE_PRIORITY):
    """擷取並輸出 properties.csv 與 properties_summary.txt。"""
    out_dir = calc.output_dir(ANALYSIS_NAME)
    data = extract_properties(calc, stage_priority)
    messages = list(data['errors']) + list(data['notes'])
    for field, title in (('total_energy_ev', '總能量'), ('lattice_parameters', '晶格常數')):
        if data[field] is None:
            messages.append('{}缺失（標記為缺失，未以 0 取代）。'.format(title))
    result = {'type': ANALYSIS_NAME, 'status': data['status'], 'messages': messages,
              'output_dir': out_dir, 'data': data, 'files': []}
    if data['status'] == STATUS_FAILED:
        return result          # 失敗不寫檔，保留過去成功的輸出
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
        csv_path = out_dir / 'properties.csv'
        write_properties_csv(csv_path, data)
        txt_path = out_dir / 'properties_summary.txt'
        txt_path.write_text(reports.properties_text(calc, data, read_settings(calc)), encoding='utf-8')
        result['files'] += [csv_path, txt_path]
    except OSError as error:
        messages.append('輸出失敗（無法寫入 {}）：{}'.format(out_dir, error))
        result['status'] = data['status'] = STATUS_FAILED
    return result


def _g(value):
    return '' if value is None else '{:.10g}'.format(value)


def write_properties_csv(path, data):
    lat = data['lattice_parameters'] or {}
    row = [data['material'], data['calculation_id'], data['folder_path'],
           data['functional'] or '', data['condition'] or '',
           _g(data['total_energy_ev']), data['atom_count'] if data['atom_count'] is not None else '',
           _g(data['total_energy_per_atom_ev']), _g(data['band_gap_ev']),
           _g(lat.get('a')), _g(lat.get('b')), _g(lat.get('c')),
           _g(lat.get('alpha')), _g(lat.get('beta')), _g(lat.get('gamma')), data['status']]
    with path.open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(CSV_COLUMNS)
        writer.writerow(row)
