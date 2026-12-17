#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""VASP 計算結果整理與比較工具（CLI）。

用法：
    python main.py                       # 自動尋找 materials 目錄
    python main.py --root C:/PythonProjects/materials

材料根目錄的搜尋順序：--root > 環境變數 VASP_MATERIALS > 程式旁的 materials
> 程式上一層的 materials > 目前目錄的 materials。
"""

import argparse
import os
import re
import sys
from pathlib import Path

from vasp_tool import STATUS_SUCCESS, compare, discovery, records, runner

HERE = Path(__file__).resolve().parent


class Back(Exception):
    """使用者要求返回上一層。"""


def ask(prompt):
    try:
        return input(prompt).strip()
    except (EOFError, KeyboardInterrupt):
        print('\n結束程式。')
        sys.exit(0)


def find_root(cli_root):
    candidates = [cli_root, os.environ.get('VASP_MATERIALS'),
                  HERE / 'materials', HERE.parent / 'materials', Path.cwd() / 'materials']
    for c in candidates:
        if c and Path(c).expanduser().is_dir():
            return Path(c).expanduser().resolve()
    return None


def ensure_root(root):
    while root is None or not root.is_dir():
        text = ask('找不到 materials 目錄，請輸入路徑（0 結束）：')
        if text == '0':
            sys.exit(0)
        p = Path(text.strip('"')).expanduser()
        if p.is_dir():
            root = p.resolve()
        else:
            print('資料夾不存在：{}'.format(p))
    return root


# ------------------------------------------------------------
# 選擇（FR-01）：與分析功能分開，選取結果在分析功能間保留
# ------------------------------------------------------------

def parse_numbers(text, count):
    picked = []
    for part in text.replace(' ', '').split(','):
        if not part:
            continue
        m = re.fullmatch(r'(\d+)-(\d+)', part)
        if m:
            lo, hi = int(m.group(1)), int(m.group(2))
            nums = range(lo, hi + 1)
        elif part.isdigit():
            nums = [int(part)]
        else:
            raise ValueError(part)
        for n in nums:
            if not 1 <= n <= count:
                raise ValueError(part)
            if n not in picked:
                picked.append(n)
    return picked


def select_calculations(root, multi, title='選擇計算'):
    """回傳已確認的計算清單；返回上一層時回傳 None。"""
    while True:
        calcs = discovery.discover(root)
        print('\n===== {}（{}）====='.format(title, '可多選' if multi else '單選'))
        if not calcs:
            print('在 {} 找不到可辨識的計算資料。'.format(root))
        last = None
        for i, c in enumerate(calcs, 1):
            if c.material != last:
                print('[{}]'.format(c.material))
                last = c.material
            print('  {:>3}. {}'.format(i, c.calc_id))
        print('  p. 手動輸入計算資料夾路徑')
        if multi:
            print('  a. 全選')
        print('  0. 返回')
        text = ask('請輸入編號{}：'.format('（例：1,3,5-7）' if multi else '')).lower()
        if text == '0':
            return None
        try:
            if text == 'p':
                chosen = []
                for part in ask('請輸入路徑（多個以分號 ; 分隔）：').split(';'):
                    if part.strip():
                        chosen.append(discovery.calc_from_path(part, root))
                if not chosen:
                    continue
            elif text == 'a' and multi:
                chosen = list(calcs)
            else:
                nums = parse_numbers(text, len(calcs))
                if not nums or (not multi and len(nums) != 1):
                    raise ValueError(text)
                chosen = [calcs[n - 1] for n in nums]
        except ValueError as error:
            print('輸入或路徑無效：{}'.format(error))
            continue
        print('\n已選取 {} 組計算：'.format(len(chosen)))
        for c in chosen:
            print('  - 材料 {} | 泛函 {} | 條件 {} | {}'.format(
                c.material, c.functional or '未知', c.condition or '無', c.path))
        reply = ask('按 Enter 確認，r 重新選擇，0 返回：').lower()
        if reply == '0':
            return None
        if reply != 'r':
            return chosen


# ------------------------------------------------------------
# 分析
# ------------------------------------------------------------

def choose_block(blocks):
    print('  ELE 有多個頻譜區塊，請選擇用於總介電常數的區塊：')
    for b in blocks:
        print('    {}. 區塊 {}（comment={}）'.format(b['index'], b['index'], b['comment'] or '無'))
    while True:
        text = ask('  區塊編號（0 = 不計算總介電常數）：')
        if text == '0':
            return None
        if text.isdigit() and int(text) in [b['index'] for b in blocks]:
            return int(text)
        print('  輸入無效。')


def print_result(result):
    print('  [{}] 狀態：{}'.format(result['type'], result['status']))
    for m in result['messages']:
        print('    - {}'.format(m))
    if result['status'] != 'failed' and result.get('files'):
        print('    輸出：{}'.format(result['output_dir']))
    data = result.get('data', {})
    if result['type'] == 'dielectric' and data.get('total') is not None:
        print('    ε_ele={:.4f}（E0={:.4g} eV） + ε_ion={:.4f} = ε_tot≈{:.4f}'.format(
            data['ele_zero'], data['ele_energy_ev'], data['ion_avg'], data['total']))
    if result['type'] == 'properties':
        for k in ('total_energy_ev', 'band_gap_ev'):
            if data.get(k) is not None:
                print('    {} = {:.6f}'.format(k, data[k]))
    if result['type'] == 'bandstructure' and data.get('band_gap_ev') is not None:
        print('    Eg = {:.4f} eV（{}），VBM k#{}，CBM k#{}'.format(
            data['band_gap_ev'], data['gap_type'], data['vbm_kpoint'], data['cbm_kpoint']))
    refresh = result.get('properties_refresh')
    if refresh:
        print('    已同步更新材料性質 TXT/CSV（狀態：{}）'.format(refresh['status']))
    if result.get('record_error'):
        print('    ！紀錄未更新：{}'.format(result['record_error']))


def run_selected(root, calcs, kinds):
    total = len(calcs)
    summary = []
    for i, calc in enumerate(calcs, 1):
        print('\n[{}/{}] {}'.format(i, total, calc.label))
        for kind in kinds:
            result = runner.run_analysis(
                calc, kind, root,
                dielectric_opts={'block_chooser': choose_block})
            print_result(result)
            summary.append((calc.label, kind, result['status']))
    if total > 1 or len(kinds) > 1:
        print('\n----- 摘要 -----')
        for label, kind, status in summary:
            print('  {:<32} {:<11} {}'.format(label, kind, status))


def analysis_menu(root, calcs):
    """已選取計算後的分析功能迴圈；切換功能不需重新選取。"""
    while True:
        print('\n===== 分析功能（已選 {} 組：{}）====='.format(
            len(calcs), ', '.join(c.label for c in calcs[:3]) + (' ...' if len(calcs) > 3 else '')))
        print('1. 介電常數分析（ELE/ION/總介電常數）')
        print('2. 材料性質（總能量、晶格常數；含已擷取的能隙）')
        print('3. 能帶結構（擷取能隙、輸出 band_structure.png）')
        print('4. 全部執行')
        print('5. 重新選擇計算目錄')
        print('0. 返回主選單')
        choice = ask('請輸入編號：')
        if choice == '0':
            return
        if choice == '5':
            new = select_calculations(root, multi=len(calcs) > 1)
            if new:
                calcs = new
        elif choice in ('1', '2', '3', '4'):
            kinds = {'1': ['dielectric'], '2': ['properties'], '3': ['bandstructure'],
                     '4': ['dielectric', 'bandstructure', 'properties']}[choice]
            run_selected(root, calcs, kinds)
        else:
            print('輸入無效。')


# ------------------------------------------------------------
# 比較（FR-03、FR-04）
# ------------------------------------------------------------

def choose_properties():
    keys = list(compare.PROPERTY_DEFS)
    while True:
        print('\n--- 選擇比較項目 ---')
        for i, k in enumerate(keys, 1):
            print('  {:>2}. {} ({})'.format(i, k, compare.PROPERTY_DEFS[k][3]))
        print('   a. 全部   0. 返回')
        text = ask('請輸入編號（例：1,3,10-12）：').lower()
        if text == '0':
            return None
        if text == 'a':
            return keys
        try:
            return [keys[n - 1] for n in parse_numbers(text, len(keys))] or None
        except ValueError:
            print('輸入無效。')


def ask_overwrite(path):
    while True:
        text = ask('檔案已存在：{}\n  o=覆寫  r=另存新名稱  s=略過：'.format(path.name)).lower()
        if text in ('o', 'r', 's'):
            return {'o': 'overwrite', 'r': 'rename', 's': 'skip'}[text]


def compare_menu(root):
    calcs = select_calculations(root, multi=True, title='選擇要比較的計算（至少 2 組較有意義）')
    if not calcs:
        return
    props = choose_properties()
    if not props:
        return
    rows, issues = compare.build_table(calcs, props)

    # 缺少結構化數據或已過時 → 提示重新擷取
    need = {}
    for calc, key, reason in issues:
        if reason in ('missing', 'stale', 'unreadable'):
            need.setdefault(calc.label, (calc, set()))[1].add(compare.required_analysis(key))
    if need:
        print('\n以下計算缺少已分析的數據（或來源檔較新）：')
        for label, (_c, kinds) in need.items():
            print('  - {}：需要 {}'.format(label, '、'.join(sorted(kinds))))
        if ask('現在重新擷取？(y/n)：').lower() == 'y':
            for _label, (calc, kinds) in need.items():
                for kind in sorted(kinds):
                    print('\n擷取 {} / {}'.format(calc.label, kind))
                    print_result(runner.run_analysis(calc, kind, root,
                                                     dielectric_opts={'block_chooser': choose_block}))
            rows, issues = compare.build_table(calcs, props)

    print('\n' + compare.table_text(rows, props))
    missing = [i for i in issues]
    if missing:
        print('\n缺失值（不納入數值運算）：')
        for calc, key, reason in missing:
            print('  - {} / {}：{}'.format(calc.label, key, {
                'nodata': '該項數值缺失', 'missing': '尚未擷取', 'stale': '來源檔較新，數據可能過時',
                'unreadable': '結構化數據無法讀取'}.get(reason, reason)))
    if any(k.startswith('total_energy') for k in props):
        print('\n注意：不同材料的總能量（或每原子能量）不可單獨作為穩定性比較依據。')

    name = ask('\n比較名稱（Enter 使用預設；0 取消）：')
    if name == '0':
        return
    charts = ask('產生比較圖表？(Y/n)：').lower() != 'n'
    try:
        out = compare.export_comparison(root, calcs, props, name or None, charts,
                                        policy='ask', ask=ask_overwrite, rows=rows, issues=issues)
    except compare.CompareError as error:
        print('輸出失敗：{}'.format(error))
        return
    print('\n已輸出至 {}'.format(out['out_dir']))
    for f in out['files']:
        print('  - {}'.format(f.name))
    for m in out['messages']:
        print('  注意：{}'.format(m))


# ------------------------------------------------------------
# 紀錄查詢（FR-06-3）
# ------------------------------------------------------------

def query_menu(root):
    try:
        data = records.load_record(root)
    except records.RecordError as error:
        print('錯誤：{}'.format(error))
        return
    materials = sorted(data['materials'])
    print('\n===== 分析紀錄查詢 =====')
    if not materials:
        print('尚無分析紀錄。')
        return
    for i, m in enumerate(materials, 1):
        print('{}. {}'.format(i, m))
    print('a. 全部   0. 返回')
    text = ask('請選擇材料：').lower()
    if text == '0':
        return
    if text == 'a':
        selected = None
    elif text.isdigit() and 1 <= int(text) <= len(materials):
        selected = materials[int(text) - 1]
    else:
        print('輸入無效。')
        return
    rows = records.query_record(root, selected)
    if not rows:
        print('尚無分析紀錄。')
        return
    for mat, cid, name, entry in rows:
        print('{} | {} | {:<10} | {:<8} | {} | {}'.format(
            mat, cid, name, entry.get('status'), entry.get('completed_at'), entry.get('output_path')))
        if entry.get('error'):
            print('      原因：{}'.format(entry['error']))


# ------------------------------------------------------------
# 主選單
# ------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(description='VASP 計算結果整理與比較工具')
    parser.add_argument('--root', help='materials 目錄路徑')
    args = parser.parse_args(argv)
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors='replace')
        except (AttributeError, ValueError):
            pass

    root = ensure_root(find_root(args.root))
    while True:
        print('\n========== VASP 計算結果整理與比較工具 ==========')
        print('材料目錄：{}'.format(root))
        print('1. 單組分析')
        print('2. 批次分析')
        print('3. 結果比較')
        print('4. 分析紀錄查詢')
        print('5. 變更材料目錄')
        print('0. 結束')
        choice = ask('請輸入編號：')
        if choice == '0':
            return 0
        if choice in ('1', '2'):
            calcs = select_calculations(root, multi=(choice == '2'))
            if calcs:
                analysis_menu(root, calcs)
        elif choice == '3':
            compare_menu(root)
        elif choice == '4':
            query_menu(root)
        elif choice == '5':
            text = ask('新的 materials 路徑：')
            p = Path(text.strip('"')).expanduser()
            if p.is_dir():
                root = p.resolve()
            else:
                print('資料夾不存在：{}'.format(p))
        else:
            print('輸入無效。')


if __name__ == '__main__':
    sys.exit(main())
