"""FR-03、FR-04：跨材料 / 跨計算條件比較與輸出。

比較時優先讀取各計算 analysis_results 下已產生的結構化數據（CSV），
不把 JSON 分析紀錄當作物理性質資料庫。缺值保持為 None，不參與數值運算。
"""

import csv
import io
import re
from collections import OrderedDict
from pathlib import Path

COMPARISON_DIR = 'comparison_results'

# key -> (來源分析, CSV 欄位, 顯示名稱, 單位)
PROPERTY_DEFS = OrderedDict([
    ('total_energy_ev', ('properties', 'total_energy_ev', 'Total energy', 'eV')),
    ('total_energy_per_atom_ev', ('properties', 'total_energy_per_atom_ev', 'Total energy per atom', 'eV/atom')),
    ('band_gap_ev', ('properties', 'band_gap_ev', 'Band gap', 'eV')),
    ('lattice_a_angstrom', ('properties', 'lattice_a_angstrom', 'Lattice a', 'Å')),
    ('lattice_b_angstrom', ('properties', 'lattice_b_angstrom', 'Lattice b', 'Å')),
    ('lattice_c_angstrom', ('properties', 'lattice_c_angstrom', 'Lattice c', 'Å')),
    ('lattice_alpha_deg', ('properties', 'lattice_alpha_deg', 'Lattice alpha', 'deg')),
    ('lattice_beta_deg', ('properties', 'lattice_beta_deg', 'Lattice beta', 'deg')),
    ('lattice_gamma_deg', ('properties', 'lattice_gamma_deg', 'Lattice gamma', 'deg')),
    ('dielectric_ele_zero', ('dielectric', 'dielectric_ele_zero', 'epsilon_ele (zero-freq approx.)', '-')),
    ('dielectric_ion', ('dielectric', 'dielectric_ion', 'epsilon_ion', '-')),
    ('dielectric_total', ('dielectric', 'dielectric_total', 'epsilon_total (approx.)', '-')),
])

SOURCE_FILES = {'properties': ('properties', 'properties.csv'),
                'dielectric': ('dielectric', 'dielectric_values.csv')}
SOURCE_INPUTS = ('vasprun.xml', 'OUTCAR', 'CONTCAR', 'EIGENVAL')


class CompareError(Exception):
    pass


def required_analysis(prop_key):
    return PROPERTY_DEFS[prop_key][0]


def _float(text):
    try:
        return float(text) if text not in (None, '') else None
    except ValueError:
        return None


def _source_csv(calc, analysis):
    folder, name = SOURCE_FILES[analysis]
    return calc.output_dir(folder) / name


def _is_stale(calc, csv_path):
    """來源 VASP 檔比結構化數據新，代表數據可能不適用。"""
    try:
        stamp = csv_path.stat().st_mtime
    except OSError:
        return False
    for sub in [calc.path] + [p for p in calc.path.iterdir() if p.is_dir()
                              and p.name != 'analysis_results']:
        for name in SOURCE_INPUTS:
            f = sub / name
            try:
                if f.is_file() and f.stat().st_mtime > stamp + 1:
                    return True
            except OSError:
                continue
    return False


def load_calc_data(calc):
    """讀取單一計算的已分析數據。

    回傳 (values, problems)。problems: {analysis: 'missing'|'stale'|'unreadable'}。
    """
    values = {key: None for key in PROPERTY_DEFS}
    problems = {}
    for analysis in SOURCE_FILES:
        path = _source_csv(calc, analysis)
        if not path.is_file():
            problems[analysis] = 'missing'
            continue
        try:
            with path.open('r', encoding='utf-8-sig', newline='') as handle:
                rows = list(csv.DictReader(handle))
        except (OSError, csv.Error):
            problems[analysis] = 'unreadable'
            continue
        if not rows:
            problems[analysis] = 'unreadable'
            continue
        row = rows[0]
        for key, (src, column, _n, _u) in PROPERTY_DEFS.items():
            if src == analysis:
                values[key] = _float(row.get(column))
        if _is_stale(calc, path):
            problems[analysis] = 'stale'
    return values, problems


def build_table(calcs, prop_keys):
    """整理比較表。回傳 (rows, issues)。

    rows   [{'calc': Calculation, 'values': {key: float|None}}]
    issues [(calc, prop_key, reason)]：reason 為 missing（需重新擷取）、stale、nodata（已分析但該值缺失）
    """
    rows, issues = [], []
    for calc in calcs:
        values, problems = load_calc_data(calc)
        for key in prop_keys:
            analysis = required_analysis(key)
            if analysis in problems:
                issues.append((calc, key, problems[analysis]))
            elif values[key] is None:
                issues.append((calc, key, 'nodata'))
        rows.append({'calc': calc, 'values': values})
    return rows, issues


def default_comparison_name(calcs):
    mats = OrderedDict((c.material, None) for c in calcs)
    return '_'.join(list(mats)[:3]) + ('_etc' if len(mats) > 3 else '') + '_comparison'


def sanitize_name(name):
    cleaned = re.sub(r'[\\/:*?"<>|\s]+', '_', str(name)).strip('._')
    return cleaned or 'comparison'


def _column(key):
    return PROPERTY_DEFS[key][1]


def write_csv(rows, prop_keys, path):
    header = ['material', 'functional', 'condition', 'calculation_id', 'folder_path'] + \
             ['{} ({})'.format(_column(k), PROPERTY_DEFS[k][3]) for k in prop_keys]
    with Path(path).open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        for row in rows:
            calc = row['calc']
            writer.writerow([calc.material, calc.functional or '', calc.condition or '',
                             calc.calc_id, str(calc.path)] +
                            ['' if row['values'][k] is None else '{:.10g}'.format(row['values'][k])
                             for k in prop_keys])


def table_text(rows, prop_keys):
    """主控台顯示用的簡易對齊表格；缺失以 N/A 顯示。"""
    head = ['calculation'] + ['{} [{}]'.format(k, PROPERTY_DEFS[k][3]) for k in prop_keys]
    body = [[row['calc'].label] + ['N/A' if row['values'][k] is None else '{:.6g}'.format(row['values'][k])
                                   for k in prop_keys] for row in rows]
    widths = [max(len(str(r[i])) for r in [head] + body) for i in range(len(head))]
    lines = ['  '.join(str(c).ljust(w) for c, w in zip(r, widths)) for r in [head] + body]
    return '\n'.join(lines)


def comparison_notes(rows, prop_keys, issues):
    lines = ['比較項目：{}'.format('、'.join(prop_keys)), '計算數量：{}'.format(len(rows)), '']
    materials = {row['calc'].material for row in rows}
    if any(k.startswith('total_energy') for k in prop_keys):
        lines.append('注意：不同材料的總能量不可直接作為穩定性比較依據；每原子能量也不能'
                     '單獨用來判定不同化學組成材料的熱力學穩定性。')
        if len(materials) > 1:
            lines.append('本次比較包含多種材料：{}。'.format('、'.join(sorted(materials))))
        lines.append('')
    if issues:
        lines.append('缺失或需注意的資料（缺失值未納入任何數值運算，圖表以 N/A 標示）：')
        for calc, key, reason in issues:
            lines.append('- {} / {}：{}'.format(calc.label, key, {
                'missing': '尚未擷取', 'stale': '來源檔較新，數據可能過時',
                'unreadable': '結構化數據無法讀取', 'nodata': '該項數值缺失'}.get(reason, reason)))
    return '\n'.join(lines) + '\n'


# ------------------------------------------------------------
# 圖表
# ------------------------------------------------------------

def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams['font.sans-serif'] = ['Microsoft JhengHei', 'Microsoft YaHei', 'SimHei',
                                       'Noto Sans CJK TC', 'DejaVu Sans']
    plt.rcParams['axes.unicode_minus'] = False
    return plt


def _save(fig, path):
    buffer = io.BytesIO()
    fig.savefig(buffer, format='png', dpi=150)
    Path(path).write_bytes(buffer.getvalue())


def plot_bar(rows, key, path):
    """長條圖；缺失值不畫並標示 N/A。回傳是否有繪出任何數值。"""
    plt = _plt()
    labels = ['{}\n{}'.format(r['calc'].material, r['calc'].calc_id) for r in rows]
    values = [r['values'][key] for r in rows]
    if all(v is None for v in values):
        return False
    fig, ax = plt.subplots(figsize=(max(6, 1.3 * len(rows) + 2), 5), constrained_layout=True)
    try:
        xs = list(range(len(rows)))
        ax.bar([x for x, v in zip(xs, values) if v is not None], [v for v in values if v is not None])
        for x, v in zip(xs, values):
            if v is None:
                ax.text(x, 0, 'N/A', ha='center', va='bottom', color='gray')
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel('{} ({})'.format(PROPERTY_DEFS[key][2], PROPERTY_DEFS[key][3]))
        ax.grid(axis='y', alpha=0.3)
        _save(fig, path)
    finally:
        plt.close(fig)
    return True


_NUM_TAIL = re.compile(r'^(.*?)(-?\d+(?:\.\d+)?)$')


def numeric_condition(calc):
    """條件標籤末段若為 前綴+數字（如 ENCUT400）回傳 (前綴, 數值)，否則 None。"""
    if not calc.condition:
        return None
    m = _NUM_TAIL.match(calc.condition.split('/')[-1])
    if not m:
        return None
    return (m.group(1) or 'condition', float(m.group(2)))


def plot_line(rows, key, path):
    """適合數值型計算條件（如 ENCUT）的折線圖。沒有可畫的折線時回傳 False。"""
    groups = OrderedDict()
    for r in rows:
        cond = numeric_condition(r['calc'])
        v = r['values'][key]
        if cond is None or v is None:
            continue
        gkey = (r['calc'].material, r['calc'].functional or '', cond[0])
        groups.setdefault(gkey, []).append((cond[1], v))
    groups = OrderedDict((k, sorted(p)) for k, p in groups.items() if len(p) >= 2)
    if not groups:
        return False
    plt = _plt()
    fig, ax = plt.subplots(figsize=(7, 5), constrained_layout=True)
    try:
        for (mat, func, prefix), points in groups.items():
            ax.plot([p[0] for p in points], [p[1] for p in points], marker='o',
                    label='{} {}'.format(mat, func).strip())
        prefixes = sorted({k[2] for k in groups})
        ax.set_xlabel(prefixes[0] if len(prefixes) == 1 else 'condition value')
        ax.set_ylabel('{} ({})'.format(PROPERTY_DEFS[key][2], PROPERTY_DEFS[key][3]))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
        _save(fig, path)
    finally:
        plt.close(fig)
    return True


# ------------------------------------------------------------
# 輸出
# ------------------------------------------------------------

def resolve_output(path, policy='rename', ask=None):
    """處理同名檔案。policy: overwrite / rename / ask。回傳路徑，或 None 表示略過。"""
    path = Path(path)
    if not path.exists() or policy == 'overwrite':
        return path
    if policy == 'ask' and ask is not None:
        choice = ask(path)
        if choice == 'overwrite':
            return path
        if choice == 'skip':
            return None
    n = 2
    while True:
        candidate = path.with_name('{}_{}{}'.format(path.stem, n, path.suffix))
        if not candidate.exists():
            return candidate
        n += 1


def export_comparison(root, calcs, prop_keys, name=None, charts=True,
                      policy='rename', ask=None, rows=None, issues=None):
    """輸出比較 CSV、圖表與說明檔到 materials/comparison_results/<name>/。

    回傳 dict：rows, files, messages, out_dir。
    """
    if not prop_keys:
        raise CompareError('尚未選擇要比較的物理性質。')
    if rows is None:
        rows, issues = build_table(calcs, prop_keys)
    issues = issues or []
    if not any(r['values'][k] is not None for r in rows for k in prop_keys):
        raise CompareError('所選計算沒有任何有效數據可供比較。請先執行對應分析。')

    name = sanitize_name(name or default_comparison_name([r['calc'] for r in rows]))
    out_dir = Path(root) / COMPARISON_DIR / name
    messages, files = [], []
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        raise CompareError('無法建立輸出資料夾 {}：{}'.format(out_dir, error))

    items = '-'.join(prop_keys) if len(prop_keys) <= 3 else '{}props'.format(len(prop_keys))
    items = sanitize_name(items)[:60]

    def target(filename):
        return resolve_output(out_dir / filename, policy, ask)

    try:
        csv_path = target('{}__{}.csv'.format(name, items))
        if csv_path:
            write_csv(rows, prop_keys, csv_path)
            files.append(csv_path)
        notes_path = target('{}__notes.txt'.format(name))
        if notes_path:
            notes_path.write_text(comparison_notes(rows, prop_keys, issues), encoding='utf-8')
            files.append(notes_path)
    except OSError as error:
        raise CompareError('輸出位置無法寫入：{}（{}）'.format(out_dir, error))

    if charts:
        for key in prop_keys:
            for suffix, func in (('bar', plot_bar), ('line', plot_line)):
                png = target('{}__{}_{}.png'.format(name, key, suffix))
                if png is None:
                    continue
                try:
                    if func(rows, key, png):
                        files.append(png)
                except ImportError:
                    messages.append('未安裝 matplotlib，略過圖表（CSV 已輸出）。')
                    return {'rows': rows, 'files': files, 'messages': messages, 'out_dir': out_dir}
                except Exception as error:   # noqa: BLE001
                    messages.append('圖表產生失敗（{} {}）：{}'.format(key, suffix, error))
    return {'rows': rows, 'files': files, 'messages': messages, 'out_dir': out_dir}
