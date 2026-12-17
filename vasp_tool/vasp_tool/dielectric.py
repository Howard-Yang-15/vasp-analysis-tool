"""FR-02-1 ~ FR-02-3：介電常數分析。

以原 dielectric_constant.py 為基礎：保留 XML 頻譜擷取、DAT 輸出與四格圖；
靜態離子介電常數改為只讀 ion/OUTCAR 的 Ionic Contribution，
總介電常數 = ε_ion + ε_ele(零頻近似)。
"""

import csv
import io
import xml.etree.ElementTree as ET

from . import STATUS_FAILED, STATUS_PARTIAL, STATUS_SUCCESS
from . import parsers, reports
from .discovery import ELE_NAMES, ION_NAMES, find_stage_dir

ANALYSIS_NAME = 'dielectric'


def tensor_avg(tensor):
    """(ε_xx + ε_yy + ε_zz) / 3"""
    return sum(tensor[i][i] for i in range(3)) / 3.0


def write_dat(blocks, output_path):
    """每個 imag/real 區段前插入空白行，採用 6 位有效數字；保留所有區塊與順序。"""
    with output_path.open('w', encoding='utf-8', newline='\n') as handle:
        for block in blocks:
            for _kind, records in block['sections']:
                handle.write('\n')
                for energy_text, _, value in records:
                    handle.write('{} {:.6g}\n'.format(energy_text, value))


def draw_spectra(blocks, material, name, filename, zoom_max, dpi, used_index=None):
    """四格圖（完整/放大 × 實部/虛部），保留原程式設計。"""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(13, 8), constrained_layout=True)
    try:
        fig.suptitle('{} - {} dielectric function'.format(material, name), fontsize=14)
        for block in blocks:
            for kind, records in block['sections']:
                energies = [r[1] for r in records]
                values = [r[2] for r in records]
                label = 'Block {}{}: {} [E={:.3g} eV: {:.6g}]'.format(
                    block['index'], ' *' if block['index'] == used_index else '',
                    'Re' if kind == 'real' else 'Im', energies[0], values[0])
                col = 0 if kind == 'real' else 1
                for row in (0, 1):
                    axes[row, col].plot(energies, values, label=label, lw=1.4)
                    axes[row, col].plot(energies[0], values[0], 'o', markersize=3)
        for row in (0, 1):
            for col in (0, 1):
                ax = axes[row, col]
                title = 'Real Re(epsilon)' if col == 0 else 'Imaginary Im(epsilon)'
                ax.set_title('{} - {}'.format(title, 'full range' if row == 0 else 'near zero'))
                ax.set_xlabel('Photon energy (eV)')
                ax.set_ylabel('Dielectric function')
                ax.axvline(0, ls='--', c='gray', alpha=0.65, lw=0.8)
                ax.grid(alpha=0.3)
                if ax.get_legend_handles_labels()[0]:
                    ax.legend(fontsize=8, loc='best')
                if row == 1:
                    ax.set_xlim(0, zoom_max)
                    wanted = 'real' if col == 0 else 'imag'
                    near = [r[2] for b in blocks for k, recs in b['sections'] if k == wanted
                            for r in recs if 0 <= r[1] <= zoom_max]
                    if near:
                        low, high = min(near), max(near)
                        pad = max((high - low) * 0.08, 0.03)
                        ax.set_ylim(low - pad, high + pad)
        buffer = io.BytesIO()
        fig.savefig(buffer, format='png', dpi=dpi)
        filename.write_bytes(buffer.getvalue())   # 避免部分 Windows 環境 savefig(路徑) 的 Errno 22
    finally:
        plt.close(fig)


def describe_blocks(blocks):
    return [{'index': b['index'], 'comment': b['comment'],
             'kinds': [k for k, _ in b['sections']]} for b in blocks]


def _read_spectrum_source(xml_path, label, messages):
    """讀取頻譜 XML；失敗時只記錄提示，不丟例外。回傳 blocks 或 None。"""
    if not xml_path.is_file():
        messages.append('{} 缺少 vasprun.xml：{}'.format(label, xml_path))
        return None
    try:
        root = parsers.read_vasprun(xml_path)
        blocks = parsers.extract_dielectric_blocks(root)
    except (ET.ParseError, OSError, ValueError) as error:
        messages.append('{} XML 解析失敗：{}'.format(label, error))
        return None
    if not blocks:
        messages.append('{} XML 沒有 <dielectricfunction>，不產生 {} 頻譜。'.format(label, label))
        return None
    return blocks


def select_ele_block(blocks, ele_block, block_chooser, messages):
    """決定用於總介電常數的區塊；無法唯一辨識時不任意選取。回傳區塊或 None。"""
    eligible = [b for b in blocks if parsers.block_section(b, 'real')]
    if not eligible:
        messages.append('ELE 頻譜沒有可用的實部資料，ε_ele 缺失。')
        return None
    if ele_block is None and len(eligible) == 1:
        return eligible[0]
    if ele_block is None and block_chooser is not None:
        ele_block = block_chooser(describe_blocks(eligible))
        if ele_block is None:
            messages.append('未指定 ELE 頻譜區塊，不計算總介電常數。')
            return None
    if ele_block is None:
        listing = '；'.join('區塊 {}（comment={}）'.format(b['index'], b['comment'] or '無')
                          for b in eligible)
        messages.append('ELE 有多個可用的頻譜區塊，無法唯一辨識：{}。請指定用於總介電常數的區塊。'
                        .format(listing))
        return None
    for b in eligible:
        if b['index'] == ele_block:
            return b
    messages.append('指定的區塊 {} 不存在或沒有實部資料。'.format(ele_block))
    return None


def analyze_dielectric(calc, ele_block=None, block_chooser=None,
                       zoom_max=5.0, dpi=150, make_plots=True, xml_name='vasprun.xml'):
    """分析單一計算目錄的介電常數。回傳 result dict（不丟出一般分析例外）。"""
    out_dir = calc.output_dir(ANALYSIS_NAME)
    messages = []
    data = {
        'ele_xml': None, 'ele_blocks': [], 'ele_block_index': None, 'ele_block_comment': '',
        'ele_energy_ev': None, 'ele_zero': None, 'e0_is_zero': None,
        'ion_outcar': None, 'ion_tensor': None, 'ion_avg': None, 'total': None,
        'ele_first_points': [], 'ion_first_points': [], 'status': STATUS_FAILED,
    }
    result = {'type': ANALYSIS_NAME, 'status': STATUS_FAILED, 'messages': messages,
              'output_dir': out_dir, 'data': data, 'files': []}

    ele_dir = find_stage_dir(calc.path, ELE_NAMES)
    ion_dir = find_stage_dir(calc.path, ION_NAMES)

    # ---- ELE 頻譜 ----
    ele_blocks = None
    if ele_dir is None:
        messages.append('找不到 ele 資料夾，ELE 數據缺失。')
    else:
        data['ele_xml'] = str(ele_dir / xml_name)
        ele_blocks = _read_spectrum_source(ele_dir / xml_name, 'ELE', messages)
    if ele_blocks:
        data['ele_blocks'] = describe_blocks(ele_blocks)
        data['ele_first_points'] = reports.spectrum_first_points('Electron', ele_blocks)
        chosen = select_ele_block(ele_blocks, ele_block, block_chooser, messages)
        if chosen is not None:
            energy_text, energy, value = parsers.block_section(chosen, 'real')[0]
            data['ele_block_index'] = chosen['index']
            data['ele_block_comment'] = chosen['comment']
            data['ele_energy_ev'] = energy
            data['ele_zero'] = value
            data['e0_is_zero'] = abs(energy) < 1e-9
            if not data['e0_is_zero']:
                messages.append('ELE 實部第一筆能量 E0={:.6g} eV 不是 0，結果僅為零頻近似。'.format(energy))

    # ---- ION 靜態張量：只讀 ion/OUTCAR 的 Ionic Contribution ----
    if ion_dir is None:
        messages.append('找不到 ion 資料夾，ION 靜態介電常數缺失。')
    else:
        outcar = ion_dir / 'OUTCAR'
        data['ion_outcar'] = str(outcar)
        if not outcar.is_file():
            messages.append('ION 缺少 OUTCAR：{}，離子介電常數標記為缺失。'.format(outcar))
        else:
            try:
                info = parsers.scan_outcar(outcar)
            except OSError as error:
                messages.append('ION OUTCAR 無法讀取：{}'.format(error))
                info = None
            if info is not None:
                if info['ionic_tensor'] is None:
                    messages.append('ION OUTCAR 缺少完整的 Ionic Contribution 張量，離子介電常數標記為缺失。')
                else:
                    data['ion_tensor'] = info['ionic_tensor']
                    data['ion_avg'] = tensor_avg(info['ionic_tensor'])

    # ---- ION 頻譜（選用；與靜態張量分開判斷）----
    ion_blocks = None
    if ion_dir is not None and (ion_dir / xml_name).is_file():
        ion_blocks = _read_spectrum_source(ion_dir / xml_name, 'ION', messages)
        if ion_blocks:
            data['ion_first_points'] = reports.spectrum_first_points('Ion', ion_blocks)

    # ---- 總介電常數 ----
    if data['ele_zero'] is not None and data['ion_avg'] is not None:
        data['total'] = data['ion_avg'] + data['ele_zero']

    # ---- 狀態 ----
    got_any = any(x is not None for x in (data['ele_zero'], data['ion_avg'])) or bool(ele_blocks) or bool(ion_blocks)
    if not got_any:
        data['status'] = result['status'] = STATUS_FAILED
        return result          # 失敗不寫入任何檔案，保留過去成功的輸出

    plot_failed = False
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
        for blocks, name, dat_name, png_name, used in (
                (ele_blocks, 'Electron', 'diel.elec.dat', 'electron_dielectric.png', data['ele_block_index']),
                (ion_blocks, 'Ion', 'diel.ion.dat', 'ion_dielectric.png', None)):
            if not blocks:
                continue
            write_dat(blocks, out_dir / dat_name)
            result['files'].append(out_dir / dat_name)
            if make_plots:
                try:
                    draw_spectra(blocks, calc.material, name, out_dir / png_name, zoom_max, dpi, used)
                    result['files'].append(out_dir / png_name)
                except ImportError:
                    plot_failed = True
                    messages.append('未安裝 matplotlib，{} 頻譜圖未輸出（DAT 已輸出）。'.format(name))
                except Exception as error:   # noqa: BLE001 - 圖片失敗不應讓 DAT 消失
                    plot_failed = True
                    messages.append('{} PNG 儲存失敗：{} ({})'.format(name, error, type(error).__name__))
        status = STATUS_SUCCESS if (data['total'] is not None and not plot_failed) else STATUS_PARTIAL
        data['status'] = result['status'] = status
        settings = _read_settings(calc)
        summary = out_dir / 'dielectric_summary.txt'
        summary.write_text(reports.dielectric_text(calc, data, messages, settings), encoding='utf-8')
        result['files'].append(summary)
        values = out_dir / 'dielectric_values.csv'
        _write_values_csv(values, calc, data)
        result['files'].append(values)
    except OSError as error:
        messages.append('輸出失敗（無法寫入 {}）：{}'.format(out_dir, error))
        data['status'] = result['status'] = STATUS_FAILED
    return result


def _read_settings(calc):
    from .properties import read_settings
    return read_settings(calc)


VALUE_COLUMNS = ['material', 'calculation_id', 'dielectric_ele_zero', 'dielectric_ele_energy_ev',
                 'dielectric_ele_block', 'dielectric_ion', 'dielectric_total', 'status']


def _g(value):
    return '' if value is None else '{:.10g}'.format(value)


def _write_values_csv(path, calc, data):
    with path.open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(VALUE_COLUMNS)
        writer.writerow([calc.material, calc.calc_id, _g(data['ele_zero']), _g(data['ele_energy_ev']),
                         data['ele_block_index'] if data['ele_block_index'] is not None else '',
                         _g(data['ion_avg']), _g(data['total']), data['status']])
