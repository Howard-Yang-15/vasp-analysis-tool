"""FR-02-5：TXT 分析報告。開頭固定列出材料、泛函、計算條件、路徑與數據來源。"""

from . import parsers

UNKNOWN = '未知'


def header_lines(calc, settings=None):
    settings = settings or {}
    lines = [
        '材料名稱：{}'.format(calc.material),
        '泛函名稱：{}'.format(
            '{}（取自資料夾路徑，未經 VASP 輸入檔驗證）'.format(calc.functional)
            if calc.functional else UNKNOWN),
        '額外計算條件：{}'.format(
            '{}（取自資料夾路徑，未經 VASP 輸入檔驗證）'.format(calc.condition)
            if calc.condition else '無'),
        '計算資料夾：{}'.format(calc.path),
    ]
    if settings:
        shown = ', '.join('{}={}'.format(k, v) for k, v in sorted(settings.items()))
        lines.append('輸入/輸出檔讀得的實際參數：{}'.format(shown))
    else:
        lines.append('輸入/輸出檔讀得的實際參數：{}（未找到 INCAR 或 OUTCAR 參數）'.format(UNKNOWN))
    return lines


def _fmt(value, spec='{:.6f}'):
    return 'N/A（缺失）' if value is None else spec.format(value)


def _tensor_lines(tensor):
    return ['   ' + '  '.join('{:14.7f}'.format(x) for x in row) for row in tensor]


def properties_text(calc, data, settings):
    lines = header_lines(calc, settings)
    lines += ['', '分析項目：材料性質（總能量、能隙、晶格常數）',
              '狀態：{}'.format(data['status']), '', '=== 分析數據 ===']
    src = data['sources']
    lines.append('總能量 (eV)：{}    來源：{}'.format(
        _fmt(data['total_energy_ev']), src.get('total_energy_ev', '缺失')))
    lines.append('原子數：{}    來源：{}'.format(
        _fmt(data['atom_count'], '{}'), src.get('atom_count', '缺失')))
    gap = data.get('band_gap_info')
    lines.append('能隙 (eV)：{}    來源：{}'.format(
        _fmt(data.get('band_gap_ev')), src.get('band_gap_ev', '缺失（尚未執行能帶結構分析）')))
    if gap:
        lines.append('   類型：{}，VBM={} eV（k 點 #{}），CBM={} eV（k 點 #{}），判定方式：{}'.format(
            gap['type'], _fmt(gap['vbm']), gap['vbm_kpoint'], _fmt(gap['cbm']), gap['cbm_kpoint'],
            gap['method']))
        lines.append('   注意：能隙沿能帶計算所用的 k 路徑取得，不保證是整個布里淵區的最小能隙。')
    lat = data['lattice_parameters'] or {}
    lsrc = src.get('lattice_parameters', '缺失')
    for key, label, unit in (('a', '晶格長度 a', 'Å'), ('b', '晶格長度 b', 'Å'), ('c', '晶格長度 c', 'Å'),
                             ('alpha', '晶格角度 α', 'degree'), ('beta', '晶格角度 β', 'degree'),
                             ('gamma', '晶格角度 γ', 'degree')):
        lines.append('{} ({})：{}    來源：{}'.format(label, unit, _fmt(lat.get(key)), lsrc))
    if data.get('notes') or data.get('errors'):
        lines += ['', '=== 備註 ===']
        lines += ['- ' + n for n in data.get('errors', []) + data.get('notes', [])]
    lines += ['', '注意：不同化學組成材料的總能量不可直接作為穩定性比較依據。']
    return '\n'.join(lines) + '\n'


def spectrum_first_points(label, blocks):
    """各頻譜區塊第一筆能量及其數值（保留原有頻譜摘要）。"""
    lines = []
    for block in blocks:
        for kind, records in block['sections']:
            _, energy, value = records[0]
            lines.append('{} block {} {} : E={:.6g} eV, epsilon={:.6g}'.format(
                label, block['index'], kind, energy, value))
    return lines


def dielectric_text(calc, data, messages, settings):
    lines = header_lines(calc, settings)
    lines += ['', '分析項目：介電常數',
              '狀態：{}'.format(data['status']),
              '注意：頻率相關頻譜的實部不等於 DFPT 靜態離子貢獻；總介電常數僅為零頻近似值。', '']

    lines.append('=== ELE（電子，頻率相關介電函數）===')
    lines.append('來源：{}'.format(data.get('ele_xml') or '缺失'))
    if data['ele_blocks']:
        for b in data['ele_blocks']:
            lines.append('  區塊 {}：comment={}，區段={}'.format(
                b['index'], b['comment'] or '（無）', '+'.join(b['kinds'])))
    if data['ele_block_index'] is not None:
        lines.append('採用區塊：{}（comment={}）'.format(
            data['ele_block_index'], data['ele_block_comment'] or '（無）'))
        lines.append('E0 = {:.6g} eV（實部第一筆能量）'.format(data['ele_energy_ev']))
        lines.append('ε_ele（三方向平均，零頻近似） = {}'.format(_fmt(data['ele_zero'])))
        if not data['e0_is_zero']:
            lines.append('警告：E0 不是 0 eV，此值僅為零頻近似，不得視為精確的靜態介電常數。')
    else:
        lines.append('採用區塊：無（ε_ele 缺失）')
    lines += ['  ' + s for s in data.get('ele_first_points', [])]
    lines.append('')

    lines.append('=== ION（離子，靜態 Ionic Contribution）===')
    lines.append('來源：{}'.format(data.get('ion_outcar') or '缺失'))
    if data['ion_tensor']:
        lines.append('完整離子介電張量：')
        lines += _tensor_lines(data['ion_tensor'])
        lines.append('ε_ion = (ε_xx + ε_yy + ε_zz) / 3 = {}'.format(_fmt(data['ion_avg'])))
    else:
        lines.append('ε_ion：缺失')
    lines += ['  ' + s for s in data.get('ion_first_points', [])]
    lines.append('')

    lines.append('=== 總介電常數（近似）===')
    if data['total'] is not None:
        lines.append('ε_tot ≈ ε_ion + ε_ele = {:.6f} + {:.6f} = {:.6f}'.format(
            data['ion_avg'], data['ele_zero'], data['total']))
        lines.append('ELE 使用區塊 {}，能量位置 E0 = {:.6g} eV'.format(
            data['ele_block_index'], data['ele_energy_ev']))
    else:
        lines.append('未計算（ELE 或 ION 數據缺失，或無法唯一決定頻譜區塊）')
    if messages:
        lines += ['', '=== 備註與提示 ===']
        lines += ['- ' + m for m in messages]
    return '\n'.join(lines) + '\n'
