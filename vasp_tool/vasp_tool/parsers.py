"""VASP 輸出檔的低階解析。只負責讀取，不做分析判斷。

大型 OUTCAR 以串流方式一次掃描並快取（NFR-06）。
"""

import math
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path


def local_tag(tag):
    """移除 XML 命名空間，只保留標籤本身。"""
    return tag.rsplit('}', 1)[-1]


def to_float(text):
    """轉為有限浮點數；VASP 的 ******** 之類無效值回傳 None。"""
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


# ------------------------------------------------------------
# vasprun.xml
# ------------------------------------------------------------

def read_vasprun(path):
    return ET.parse(str(path)).getroot()


def extract_dielectric_blocks(root):
    """讀取每組 dielectricfunction（沿用原程式的擷取規則）。

    回傳 list of dict：
        index    在 XML 中的順序（從 1 起算）
        comment  XML 的 comment 屬性（如 density-density），可能為空
        sections [('imag'|'real', [(能量文字, 能量, 三方向平均值), ...]), ...]
    沒有 dielectricfunction 時回傳空串列。
    """
    blocks = []
    for element in root.iter():
        if local_tag(element.tag) != 'dielectricfunction':
            continue
        sections = []
        for section in element:
            kind = local_tag(section.tag)
            if kind not in ('imag', 'real'):
                continue
            records = []
            for row in section.iter():
                if local_tag(row.tag) != 'r' or not row.text:
                    continue
                fields = row.text.split()
                if len(fields) < 4:
                    raise ValueError('dielectricfunction <r> 欄位不足')
                energy = float(fields[0])
                value = (float(fields[1]) + float(fields[2]) + float(fields[3])) / 3.0
                records.append((fields[0], energy, value))
            if records:
                sections.append((kind, records))
        if sections:
            blocks.append({'index': len(blocks) + 1,
                           'comment': element.get('comment', ''),
                           'sections': sections})
    return blocks


def block_section(block, kind):
    for k, records in block['sections']:
        if k == kind:
            return records
    return None


def xml_total_energy(root):
    """最後一個有效的 e_fr_energy（free energy TOTEN）。"""
    for calc in reversed(root.findall('calculation')):
        energy = calc.find('energy')
        if energy is None:
            continue
        for item in energy.findall('i'):
            if item.get('name') == 'e_fr_energy':
                value = to_float(item.text)
                if value is not None:
                    return value
    return None


def xml_atom_count(root):
    atoms = root.find('atominfo/atoms')
    if atoms is not None and atoms.text:
        try:
            return int(atoms.text.strip())
        except ValueError:
            pass
    return None


def _basis_from_structure(structure):
    varray = None
    crystal = structure.find('crystal')
    if crystal is not None:
        for va in crystal.findall('varray'):
            if va.get('name') == 'basis':
                varray = va
    if varray is None:
        return None
    rows = []
    for v in varray.findall('v'):
        vals = [to_float(x) for x in (v.text or '').split()]
        if len(vals) >= 3 and all(x is not None for x in vals[:3]):
            rows.append(vals[:3])
    return rows if len(rows) == 3 else None


def xml_final_basis(root):
    """最終結構的晶格向量（Å）。優先 finalpos，其次最後一個 calculation 的結構。"""
    for structure in root.findall('structure'):
        if structure.get('name') == 'finalpos':
            basis = _basis_from_structure(structure)
            if basis:
                return basis
    for calc in reversed(root.findall('calculation')):
        structure = calc.find('structure')
        if structure is not None:
            basis = _basis_from_structure(structure)
            if basis:
                return basis
    return None


# ------------------------------------------------------------
# OUTCAR（串流掃描，一次取得所有需要的資訊；不含能隙）
# ------------------------------------------------------------

_TOTEN = re.compile(r'free\s+energy\s+TOTEN\s*=\s*(\S+)')
_NIONS = re.compile(r'NIONS\s*=\s*(\d+)')
_ENCUT = re.compile(r'ENCUT\s*=\s*([\d.]+)\s*eV')
IONIC_MARK = 'MACROSCOPIC STATIC DIELECTRIC TENSOR IONIC CONTRIBUTION'
_cache = {}


def scan_outcar(path):
    """掃描 OUTCAR。回傳 dict（檔案不存在或無法讀取時丟出 OSError）。

    toten          最後一個有效 free energy TOTEN (eV)
    nions          原子數
    encut          ENCUT (eV)
    completed      是否含 VASP 正常結束的計時資訊
    ionic_tensor   最後一組完整的 3x3 Ionic Contribution 靜態介電張量
    """
    path = Path(path)
    stat = path.stat()
    key = (str(path.resolve()), stat.st_mtime_ns, stat.st_size)
    if key in _cache:
        return _cache[key]

    info = {'toten': None, 'nions': None, 'encut': None, 'completed': False,
            'ionic_tensor': None}
    with path.open('r', encoding='utf-8', errors='replace') as handle:
        iterator = iter(handle)
        for line in iterator:
            if 'free' in line and 'TOTEN' in line:
                m = _TOTEN.search(line)
                if m and to_float(m.group(1)) is not None:
                    info['toten'] = to_float(m.group(1))
                continue
            if info['nions'] is None and 'NIONS' in line:
                m = _NIONS.search(line)
                if m:
                    info['nions'] = int(m.group(1))
            if info['encut'] is None and 'ENCUT' in line:
                m = _ENCUT.search(line)
                if m:
                    info['encut'] = to_float(m.group(1))
            if 'General timing and accounting' in line:
                info['completed'] = True
            if IONIC_MARK in line:
                rows = []
                for _ in range(8):
                    nxt = next(iterator, None)
                    if nxt is None:
                        break
                    s = nxt.strip()
                    if not s or set(s) <= set('-= '):
                        if rows:
                            break
                        continue
                    parts = s.split()
                    vals = [to_float(x) for x in parts]
                    if len(parts) == 3 and all(v is not None for v in vals):
                        rows.append(vals)
                        if len(rows) == 3:
                            break
                    else:
                        break
                if len(rows) == 3:
                    info['ionic_tensor'] = rows
                continue
    _cache[key] = info
    return info


# ------------------------------------------------------------
# CONTCAR / POSCAR
# ------------------------------------------------------------

def parse_poscar(path):
    """讀取 CONTCAR/POSCAR。回傳 {'basis': 3x3 (Å), 'atom_count': int|None}。"""
    lines = Path(path).read_text(encoding='utf-8', errors='replace').splitlines()
    if len(lines) < 7:
        raise ValueError('檔案行數不足')
    scale_parts = [float(x) for x in lines[1].split()]
    vectors = [[float(x) for x in lines[i].split()[:3]] for i in (2, 3, 4)]
    if len(scale_parts) == 3:
        vectors = [[v[j] * scale_parts[j] for j in range(3)] for v in vectors]
    elif scale_parts[0] < 0:
        vol = abs(_det(vectors))
        factor = (abs(scale_parts[0]) / vol) ** (1.0 / 3.0)
        vectors = [[x * factor for x in v] for v in vectors]
    else:
        vectors = [[x * scale_parts[0] for x in v] for v in vectors]
    first = lines[5].split()
    count_line = lines[6].split() if first and not first[0].lstrip('+-').isdigit() else first
    try:
        atom_count = sum(int(x) for x in count_line)
    except ValueError:
        atom_count = None
    return {'basis': vectors, 'atom_count': atom_count}


def _det(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def lattice_parameters(basis):
    """晶格向量 → a、b、c (Å) 與 α、β、γ (degree)。"""
    def norm(v):
        return math.sqrt(sum(x * x for x in v))

    def angle(u, v):
        cos = sum(x * y for x, y in zip(u, v)) / (norm(u) * norm(v))
        return math.degrees(math.acos(max(-1.0, min(1.0, cos))))

    a, b, c = basis
    return {'a': norm(a), 'b': norm(b), 'c': norm(c),
            'alpha': angle(b, c), 'beta': angle(a, c), 'gamma': angle(a, b)}


# ------------------------------------------------------------
# INCAR
# ------------------------------------------------------------

def parse_incar(path):
    """簡易 INCAR 解析（KEY = VALUE，忽略註解）。"""
    result = {}
    text = Path(path).read_text(encoding='utf-8', errors='replace')
    for raw in text.splitlines():
        line = re.split(r'[#!]', raw, maxsplit=1)[0]
        for part in line.split(';'):
            if '=' in part:
                key, value = part.split('=', 1)
                key = key.strip().upper()
                if key:
                    result[key] = value.strip()
    return result
