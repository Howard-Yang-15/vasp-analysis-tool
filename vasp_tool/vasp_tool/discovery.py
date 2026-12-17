"""FR-01：材料與計算資料夾的探索與辨識。

有效計算目錄：其下存在 ele / ion 等可辨識的子資料夾，或直接有 VASP 輸出檔。
不以固定目錄深度為依據，因此 materials/BeO/PBE 與
materials/BeO/PBE/ENCUT400 都能被辨識。
"""

import re
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

ELE_NAMES = ('ele', 'electronic', 'electron')
ION_NAMES = ('ion', 'ionic')
BS_NAMES = ('bandstructure', 'band_structure', 'bs', 'band')
VASP_FILES = ('OUTCAR', 'vasprun.xml', 'CONTCAR', 'EIGENVAL')
EXCLUDED_DIRS = {'analysis_results', 'comparison_results', 'structure', 'convergence'}
DEFAULT_CALC_ID = '(default)'
MAX_DEPTH = 5


@dataclass(frozen=True)
class Calculation:
    path: Path                  # 計算資料夾（絕對路徑）
    root: Optional[Path]        # materials 根目錄（若計算在其外則為 None）
    material: str
    calc_id: str                # 相對於材料目錄的路徑，如 PBE 或 PBE/ENCUT400
    functional: Optional[str]   # 取自路徑，未經 VASP 輸入檔驗證
    condition: Optional[str]    # 額外計算條件標籤（路徑），如 ENCUT400

    @property
    def label(self):
        return '{}/{}'.format(self.material, self.calc_id)

    def output_dir(self, name):
        return self.path / 'analysis_results' / name

    def record_output_path(self, name):
        """寫入 JSON 的結果位置：相對於 materials 的 posix 路徑。"""
        out = self.output_dir(name)
        if self.root is not None:
            try:
                return out.relative_to(self.root).as_posix()
            except ValueError:
                pass
        return out.as_posix()


def natural_key(value):
    name = str(value)
    return ([int(p) if i % 2 else p.casefold()
             for i, p in enumerate(re.split(r'([0-9]+)', name))], name)


def find_stage_dir(calc_path, names):
    """在計算資料夾下找 ele / ion 等子資料夾（不分大小寫）。

    同時有多個別名時，優先採用內含 VASP 輸出檔者。
    """
    calc_path = Path(calc_path)
    if not calc_path.is_dir():
        return None
    try:
        children = [p for p in calc_path.iterdir() if p.is_dir()]
    except OSError:
        return None
    found = []
    for name in names:
        for child in sorted(children, key=lambda p: p.name):
            if child.name.casefold() == name.casefold():
                found.append(child)
    for child in found:
        if any((child / f).is_file() for f in VASP_FILES):
            return child
    return found[0] if found else None


def is_calculation_dir(path):
    path = Path(path)
    if not path.is_dir():
        return False
    # 只有資料夾名稱不夠（例如 INCAR_templates/ele 只放輸入範本）：
    # 計算根目錄或 ele/ion 子資料夾內至少要有一個 VASP 輸出檔。
    places = [path, find_stage_dir(path, ELE_NAMES), find_stage_dir(path, ION_NAMES),
              find_stage_dir(path, BS_NAMES)]
    return any((d / f).is_file() for d in places if d for f in VASP_FILES)


def _visible_subdirs(path):
    try:
        subs = [p for p in path.iterdir() if p.is_dir()]
    except OSError:
        return []
    return sorted((p for p in subs
                   if not p.name.startswith('.') and p.name.casefold() not in EXCLUDED_DIRS
                   and 'template' not in p.name.casefold()),
                  key=lambda p: natural_key(p.name))


def make_calculation(path, root=None):
    """由計算資料夾路徑建立 Calculation，並由路徑推得材料/泛函/條件標籤。"""
    path = Path(path).expanduser().resolve()
    root = Path(root).resolve() if root is not None else None
    parts = None
    if root is not None:
        try:
            parts = path.relative_to(root).parts
        except ValueError:
            parts = None
    if parts:
        material = parts[0]
        rest = parts[1:]
    else:
        root = None
        material = path.parent.name or path.name
        rest = (path.name,)
    if rest:
        calc_id = '/'.join(rest)
        functional = rest[0]
        condition = '/'.join(rest[1:]) or None
    else:
        calc_id, functional, condition = DEFAULT_CALC_ID, None, None
    return Calculation(path, root, material, calc_id, functional, condition)


def discover(root) -> List[Calculation]:
    """掃描 materials 目錄，列出所有可辨識的計算目錄。"""
    root = Path(root)
    found = []
    if not root.is_dir():
        return found

    def walk(directory, depth):
        if is_calculation_dir(directory):
            found.append(make_calculation(directory, root))
            return
        if depth >= MAX_DEPTH:
            return
        for sub in _visible_subdirs(directory):
            walk(sub, depth + 1)

    for material_dir in _visible_subdirs(root):
        walk(material_dir, 0)
    return found


def calc_from_path(path, root=None):
    """使用者指定路徑；無效時丟出 ValueError（呼叫端顯示提示並重選）。"""
    p = Path(str(path).strip().strip('"')).expanduser()
    if not p.exists():
        raise ValueError('資料夾不存在：{}'.format(p))
    if not p.is_dir():
        raise ValueError('不是資料夾：{}'.format(p))
    try:
        list(p.iterdir())
    except OSError as error:
        raise ValueError('無法存取資料夾：{} ({})'.format(p, error))
    if not is_calculation_dir(p):
        raise ValueError('找不到可辨識的計算資料（ele/ion 子資料夾或 OUTCAR/vasprun.xml/CONTCAR）：{}'.format(p))
    return make_calculation(p, root)
