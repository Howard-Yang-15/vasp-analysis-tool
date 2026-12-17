"""能帶結構分析：由 bandstructure 資料夾擷取能隙並輸出 band_structure.png。

數據擷取與繪圖沿用 bandstructure.py 的做法：
    - POSCAR（缺少時退而用 CONTCAR）、EIGENVAL、KPOINTS（Line-mode）、OUTCAR
    - ISPIN=1 且 NELECT/2 為整數：以 NELECT/2 決定價帶數；否則以 EIGENVAL 佔據數判定
    - 能隙 = CBM - VBM，沿所提供的 k 路徑（不保證是整個布里淵區的最小能隙）
    - 預設以 OUTCAR 的 E-fermi 為能量零點，圖框預設 -20 ~ 20 eV

需要 numpy 與 matplotlib。
"""

import csv
import io
import re

from . import STATUS_FAILED, STATUS_PARTIAL, STATUS_SUCCESS
from . import parsers, reports
from .discovery import find_stage_dir

ANALYSIS_NAME = 'bandstructure'
BS_NAMES = ('bandstructure', 'band_structure', 'bs', 'band')
PNG_NAME = 'band_structure.png'
REQUIRED = ('EIGENVAL', 'KPOINTS', 'OUTCAR')
GAP_CSV = 'band_gap.csv'
GAP_COLUMNS = ['material', 'calculation_id', 'band_gap_ev', 'vbm_ev', 'cbm_ev',
               'vbm_kpoint', 'cbm_kpoint', 'gap_type', 'method', 'fermi_ev',
               'bandstructure_folder', 'status']


# ------------------------------------------------------------
# 讀檔（沿用原 bandstructure.py）
# ------------------------------------------------------------

def read_eigenval(path):
    import numpy as np
    lines = path.read_text(errors='replace').splitlines()
    if len(lines) < 6:
        raise ValueError('EIGENVAL 檔案不完整：不足 6 行。')
    head = lines[5].split()
    nk, nb = int(head[1]), int(head[2])
    kpts, energies, occs = [], [], []
    i = 6
    for _ in range(nk):
        while i < len(lines) and not lines[i].strip():
            i += 1
        if i >= len(lines):
            raise ValueError('EIGENVAL 不完整：缺少第 {} 個 k 點資料。'.format(len(kpts) + 1))
        kpts.append([float(x) for x in lines[i].split()[:3]])
        i += 1
        eb, ob = [], []
        for _ in range(nb):
            if i >= len(lines):
                raise ValueError('EIGENVAL 不完整：第 {} 個 k 點的能帶資料不足。'.format(len(kpts)))
            fields = lines[i].split()
            # ISPIN=1: index, E, occ；ISPIN=2: index, E_up, E_dn, occ_up, occ_dn
            if len(fields) >= 5:
                eb.append([float(fields[1]), float(fields[2])])
                ob.append([float(fields[3]), float(fields[4])])
            else:
                eb.append([float(fields[1])])
                ob.append([float(fields[2])])
            i += 1
        energies.append(eb)
        occs.append(ob)
    return np.array(kpts), np.array(energies), np.array(occs)


def read_kpoints(path):
    import numpy as np
    lines = path.read_text(errors='replace').splitlines()
    nper = int(lines[1].split()[0])
    if 'line' not in lines[2].lower():
        raise ValueError('KPOINTS 必須使用 Line-mode。')
    mode = lines[3].strip().lower()
    if not (mode.startswith('r') or mode.startswith('c') or mode.startswith('k')):
        raise ValueError('KPOINTS 第四行必須為 Reciprocal 或 Cartesian。')
    endpoints = []
    for line in lines[4:]:
        if not line.strip():
            continue
        left, sep, right = line.partition('!')
        fields = left.split()
        if len(fields) < 3:
            continue
        coords = np.array([float(x) for x in fields[:3]])
        label = right.strip() if sep else (' '.join(fields[3:]).strip() if len(fields) > 3 else '')
        endpoints.append((coords, label))
    if len(endpoints) % 2:
        raise ValueError('KPOINTS 的端點數不是偶數。')
    return nper, mode, [(endpoints[i], endpoints[i + 1]) for i in range(0, len(endpoints), 2)]


def read_outcar_values(path):
    """串流讀取 OUTCAR：最後一個 E-fermi 與第一個 NELECT。"""
    fermi = nelect = None
    with path.open('r', encoding='utf-8', errors='replace') as handle:
        for line in handle:
            if 'E-fermi' in line:
                m = re.search(r'E-fermi\s*:\s*([-+\d.Ee]+)', line)
                if m:
                    fermi = float(m.group(1))
            elif nelect is None and 'NELECT' in line:
                m = re.search(r'NELECT\s*=\s*([\d.]+)', line)
                if m:
                    nelect = float(m.group(1))
    return fermi, nelect


def label_fmt(label):
    label = label.strip()
    if label.upper() in ('GAMMA', 'Γ', 'G'):
        return r'$\Gamma$'
    return label or '?'


# ------------------------------------------------------------
# VBM / CBM
# ------------------------------------------------------------

def find_extrema(en, occ, nelect):
    """回傳 dict：vbm、cbm、masks、method、位置索引。"""
    import numpy as np
    nk, nb, nspin = en.shape
    if nspin == 1 and nelect is not None and abs(nelect / 2 - round(nelect / 2)) < 1e-6:
        nval = int(round(nelect / 2))
        if not 0 < nval < nb:
            raise ValueError('由 NELECT 推得的價帶數不合理。')
        valence = np.zeros_like(en, dtype=bool)
        valence[:, :nval, :] = True
        conduction = ~valence
        method = 'NELECT/2（非自旋極化）'
    else:
        valence = occ > 0.5
        conduction = occ < 0.5
        if not valence.any() or not conduction.any():
            raise ValueError('無法由 occupation 確定 VBM/CBM。')
        method = 'EIGENVAL occupation'
    vbm = float(en[valence].max())
    cbm = float(en[conduction].min())
    vb_idx = np.unravel_index(np.argmax(np.where(valence, en, -np.inf)), en.shape)
    cb_idx = np.unravel_index(np.argmin(np.where(conduction, en, np.inf)), en.shape)
    return {'vbm': vbm, 'cbm': cbm, 'valence': valence, 'conduction': conduction,
            'method': method, 'vb_idx': vb_idx, 'cb_idx': cb_idx}


# ------------------------------------------------------------
# 繪圖（沿用原圖樣式）
# ------------------------------------------------------------

def draw_band(lat, kpts, en, nper, mode, segments, ext, zero, align, material,
              emin, emax, gap, png_path):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    nk, nb, nspin = en.shape
    reciprocal = 2 * np.pi * np.linalg.inv(lat).T
    cart = kpts @ reciprocal if mode.startswith(('r', 'k')) else kpts * (2 * np.pi)
    x = np.zeros(nk)
    segment_ranges, boundaries = [], []
    cursor = 0.0
    for s, (start, end) in enumerate(segments):
        lo, hi = s * nper, (s + 1) * nper
        x[lo] = cursor
        for j in range(lo + 1, hi):
            x[j] = x[j - 1] + np.linalg.norm(cart[j] - cart[j - 1])
        cursor = x[hi - 1]
        segment_ranges.append((lo, hi))
        boundaries.append((x[lo], start[1]))
        boundaries.append((x[hi - 1], end[1]))
    ticks, labels = [], []
    for pos, lab in boundaries:
        if ticks and abs(pos - ticks[-1]) < 1e-7:
            formatted = label_fmt(lab)
            if labels[-1] != formatted:
                labels[-1] = labels[-1] + '|' + formatted
        else:
            ticks.append(pos)
            labels.append(label_fmt(lab))

    fig, ax = plt.subplots(figsize=(10, 6), dpi=150)
    try:
        for lo, hi in segment_ranges:
            for spin in range(nspin):
                for band in range(nb):
                    ax.plot(x[lo:hi], en[lo:hi, band, spin] - zero,
                            color='#2367d1' if spin == 0 else '#d94a4a', linewidth=0.9)
        for t in ticks[1:-1]:
            ax.axvline(t, color='0.7', linewidth=0.75)
        ax.axhline(0, color='0.25', linestyle='--', linewidth=0.85)
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels)
        ax.set_xlim(0, x[-1])
        ax.set_ylim(emin, emax)

        vb_x, cb_x = float(x[ext['vb_idx'][0]]), float(x[ext['cb_idx'][0]])
        vb_y, cb_y = ext['vbm'] - zero, ext['cbm'] - zero
        ax.scatter([vb_x], [vb_y], s=55, color='#d62728', edgecolor='white', linewidth=0.8, zorder=8)
        ax.scatter([cb_x], [cb_y], s=55, color='#198754', edgecolor='white', linewidth=0.8, zorder=8)
        ax.annotate('VBM', xy=(vb_x, vb_y), xytext=(8, -19), textcoords='offset points',
                    fontsize=10, fontweight='bold', color='#b42318', zorder=9)
        ax.annotate('CBM', xy=(cb_x, cb_y), xytext=(8, 9), textcoords='offset points',
                    fontsize=10, fontweight='bold', color='#167047', zorder=9)
        if emin <= vb_y <= emax and emin <= cb_y <= emax:
            # 雙箭頭只是能隙標示；間接能隙時不代表真實的躍遷方向
            ax.annotate('', xy=(cb_x, cb_y), xytext=(vb_x, vb_y),
                        arrowprops=dict(arrowstyle='<->', color='#333333', lw=1.8,
                                        mutation_scale=15, shrinkA=6, shrinkB=6), zorder=7)
            ax.annotate('Eg = %.4f eV' % gap, xy=((vb_x + cb_x) / 2, (vb_y + cb_y) / 2),
                        xytext=(13, 0), textcoords='offset points', ha='left', va='center',
                        fontsize=11, fontweight='bold', color='#222222',
                        bbox=dict(facecolor='white', edgecolor='none', alpha=0.90, pad=3), zorder=9)
        ax.set_ylabel('Energy (eV) — %s = 0' % {'vbm': 'VBM', 'fermi': 'Fermi',
                                                'none': 'original reference'}[align])
        ax.set_title('%s Band Structure' % material)
        ax.tick_params(axis='x', length=0, pad=8)
        fig.tight_layout()
        buffer = io.BytesIO()
        fig.savefig(buffer, format='png', dpi=300)
        png_path.write_bytes(buffer.getvalue())
    finally:
        plt.close(fig)


# ------------------------------------------------------------
# 分析主程式
# ------------------------------------------------------------

def find_bs_dir(calc_path):
    return find_stage_dir(calc_path, BS_NAMES)


def analyze_bandstructure(calc, align='fermi', emin=None, emax=None, make_plot=True):
    """擷取能隙並輸出 band_structure.png、band_gap.csv、band_structure_summary.txt。"""
    out_dir = calc.output_dir(ANALYSIS_NAME)
    messages = []
    data = {'bs_dir': None, 'band_gap_ev': None, 'vbm': None, 'cbm': None,
            'vbm_kpoint': None, 'cbm_kpoint': None, 'gap_type': None, 'method': None,
            'fermi': None, 'align': align, 'nk': None, 'nb': None, 'nspin': None,
            'kpath': None, 'status': STATUS_FAILED, 'png': None}
    result = {'type': ANALYSIS_NAME, 'status': STATUS_FAILED, 'messages': messages,
              'output_dir': out_dir, 'data': data, 'files': []}

    emin = -20.0 if emin is None else emin
    emax = 20.0 if emax is None else emax
    if emin >= emax:
        messages.append('emin 必須小於 emax。')
        return result
    bs = find_bs_dir(calc.path)
    if bs is None:
        messages.append('找不到 bandstructure 資料夾（可用名稱：{}）。'.format('、'.join(BS_NAMES)))
        return result
    data['bs_dir'] = str(bs)
    poscar = bs / 'POSCAR'
    if not poscar.is_file() and (bs / 'CONTCAR').is_file():
        poscar = bs / 'CONTCAR'
        messages.append('bandstructure 資料夾沒有 POSCAR，改用 CONTCAR 取得晶格。')
    missing = [n for n in REQUIRED if not (bs / n).is_file()]
    if not poscar.is_file():
        missing.insert(0, 'POSCAR')
    if missing:
        messages.append('bandstructure 缺少檔案：{}；資料夾：{}'.format(', '.join(missing), bs))
        return result

    try:
        import numpy as np
        lat = np.array(parsers.parse_poscar(poscar)['basis'])
        kpts, en, occ = read_eigenval(bs / 'EIGENVAL')
        nper, mode, segments = read_kpoints(bs / 'KPOINTS')
        fermi, nelect = read_outcar_values(bs / 'OUTCAR')
        nk, nb, nspin = en.shape
        if nk != len(segments) * nper:
            raise ValueError('EIGENVAL 有 {} k 點，但 KPOINTS 指定 {} 段 × {} = {} 點。'.format(
                nk, len(segments), nper, len(segments) * nper))
        ext = find_extrema(en, occ, nelect)
    except ImportError:
        messages.append('未安裝 numpy，無法分析能帶：python -m pip install numpy')
        return result
    except (ValueError, IndexError, OSError, np.linalg.LinAlgError) as error:
        messages.append('能帶資料無法解析：{}'.format(error))
        return result

    raw_gap = ext['cbm'] - ext['vbm']
    if raw_gap <= 0:
        gap_type = 'metallic'
        messages.append('VBM ≥ CBM（沿此路徑價帶與導帶重疊），能隙記為 0。')
    else:
        gap_type = 'direct' if ext['vb_idx'][0] == ext['cb_idx'][0] else 'indirect'
    messages.append('能隙沿所提供的 k 路徑計算，不保證是整個布里淵區的最小能隙。')

    use_align = align
    if align == 'fermi' and fermi is None:
        use_align = 'vbm'
        messages.append('OUTCAR 找不到 E-fermi，圖的能量零點改用 VBM。')
    zero = {'vbm': ext['vbm'], 'fermi': fermi, 'none': 0.0}[use_align]

    data.update({'band_gap_ev': max(raw_gap, 0.0), 'vbm': ext['vbm'], 'cbm': ext['cbm'],
                 'vbm_kpoint': int(ext['vb_idx'][0]) + 1, 'cbm_kpoint': int(ext['cb_idx'][0]) + 1,
                 'gap_type': gap_type, 'method': ext['method'], 'fermi': fermi,
                 'align': use_align, 'nk': nk, 'nb': nb, 'nspin': nspin,
                 'kpath': ' – '.join('{} → {}'.format(a[1], b[1]) for a, b in segments)})

    plot_failed = False
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
        if make_plot:
            png = out_dir / PNG_NAME
            try:
                draw_band(lat, kpts, en, nper, mode, segments, ext, zero, use_align,
                          calc.material, emin, emax, max(raw_gap, 0.0), png)
                data['png'] = str(png)
                result['files'].append(png)
            except ImportError:
                plot_failed = True
                messages.append('未安裝 matplotlib，{} 未輸出（能隙已擷取）。'.format(PNG_NAME))
            except Exception as error:   # noqa: BLE001
                plot_failed = True
                messages.append('{} 儲存失敗：{} ({})'.format(PNG_NAME, error, type(error).__name__))
        data['status'] = result['status'] = STATUS_PARTIAL if plot_failed else STATUS_SUCCESS
        csv_path = out_dir / GAP_CSV
        _write_gap_csv(csv_path, calc, data)
        txt_path = out_dir / 'band_structure_summary.txt'
        from .properties import read_settings
        txt_path.write_text(summary_text(calc, data, messages, read_settings(calc)), encoding='utf-8')
        result['files'] += [csv_path, txt_path]
    except OSError as error:
        messages.append('輸出失敗（無法寫入 {}）：{}'.format(out_dir, error))
        data['status'] = result['status'] = STATUS_FAILED
    return result


def summary_text(calc, data, messages, settings):
    lines = reports.header_lines(calc, settings)
    lines += ['', '分析項目：能帶結構（能隙）', '狀態：{}'.format(data['status']), '',
              '=== 能隙 ===', '來源資料夾：{}'.format(data['bs_dir']),
              '能隙 (eV)：{:.6f}（{}）'.format(data['band_gap_ev'], data['gap_type']),
              'VBM = {:.6f} eV（k 點 #{}），CBM = {:.6f} eV（k 點 #{}）'.format(
                  data['vbm'], data['vbm_kpoint'], data['cbm'], data['cbm_kpoint']),
              'VBM/CBM 判定方式：{}'.format(data['method']),
              'k 點數 {}，能帶數 {}，自旋通道數 {}'.format(data['nk'], data['nb'], data['nspin']),
              'k 路徑：{}'.format(data['kpath']),
              'E-fermi：{}'.format('缺失' if data['fermi'] is None else '{:.6f} eV'.format(data['fermi'])),
              '圖的能量零點：{}'.format(data['align'])]
    if data['png']:
        lines.append('能帶圖：{}'.format(data['png']))
    if messages:
        lines += ['', '=== 備註 ===']
        lines += ['- ' + m for m in messages]
    return '\n'.join(lines) + '\n'


def _g(value):
    return '' if value is None else '{:.10g}'.format(value)


def _write_gap_csv(path, calc, data):
    with path.open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(GAP_COLUMNS)
        writer.writerow([calc.material, calc.calc_id, _g(data['band_gap_ev']), _g(data['vbm']),
                         _g(data['cbm']), data['vbm_kpoint'], data['cbm_kpoint'], data['gap_type'],
                         data['method'], _g(data['fermi']), data['bs_dir'], data['status']])


def load_band_gap(calc):
    """讀取先前輸出的 band_gap.csv；沒有或無法讀取時回傳 None。"""
    path = calc.output_dir(ANALYSIS_NAME) / GAP_CSV
    try:
        with path.open('r', encoding='utf-8-sig', newline='') as handle:
            rows = list(csv.DictReader(handle))
        row = rows[0]
        gap = float(row['band_gap_ev'])
    except (OSError, IndexError, KeyError, ValueError, csv.Error):
        return None
    def num(key):
        try:
            return float(row[key])
        except (KeyError, ValueError):
            return None
    return {'gap': gap, 'vbm': num('vbm_ev'), 'cbm': num('cbm_ev'),
            'vbm_kpoint': row.get('vbm_kpoint'), 'cbm_kpoint': row.get('cbm_kpoint'),
            'type': row.get('gap_type'), 'method': row.get('method'),
            'folder': row.get('bandstructure_folder'), 'path': str(path)}
