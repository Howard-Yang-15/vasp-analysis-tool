"""FR-06：集中式分析紀錄 materials/analysis_record.json。

- 同一材料、計算識別、分析類型只保留最新一次紀錄
- 更新時不覆蓋其他紀錄；檔案無法解析時拒絕寫入，避免清空既有內容
- 以暫存檔 + os.replace 安全寫入，寫入失敗不破壞原檔
"""

import json
import os
from datetime import datetime
from pathlib import Path

RECORD_NAME = 'analysis_record.json'


class RecordError(Exception):
    pass


def record_path(root):
    return Path(root) / RECORD_NAME


def load_record(root):
    """讀取紀錄；檔案不存在回傳空結構；無法解析則丟出 RecordError。"""
    path = record_path(root)
    if not path.exists():
        return {'materials': {}}
    try:
        data = json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError) as error:
        raise RecordError('分析紀錄檔無法讀取或解析，未做任何修改：{} ({})'.format(path, error))
    if not isinstance(data, dict) or not isinstance(data.get('materials', {}), dict):
        raise RecordError('分析紀錄檔格式異常，未做任何修改：{}'.format(path))
    data.setdefault('materials', {})
    return data


def _safe_write(path, data):
    tmp = path.with_name(path.name + '.tmp')
    try:
        with tmp.open('w', encoding='utf-8') as handle:
            json.dump(data, handle, ensure_ascii=False, indent=2)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(str(tmp), str(path))
    except OSError as error:
        try:
            if tmp.exists():
                tmp.unlink()
        except OSError:
            pass
        raise RecordError('無法寫入分析紀錄：{} ({})，既有紀錄未被修改。'.format(path, error))


def update_record(root, material, calc_id, analysis, status, output_path, message=None):
    """新增或更新單一分析項目，保留其他所有紀錄。"""
    data = load_record(root)
    materials = data['materials']
    calc_entry = materials.setdefault(material, {}).setdefault(calc_id, {})
    analyses = calc_entry.setdefault('analyses', {})
    entry = {'status': status,
             'completed_at': datetime.now().astimezone().isoformat(timespec='seconds'),
             'output_path': output_path}
    if message:
        entry['error'] = message
    analyses[analysis] = entry
    _safe_write(record_path(root), data)
    return entry


def query_record(root, material=None, calc_id=None):
    """回傳 [(material, calc_id, analysis, entry)]；沒有紀錄時回傳空串列（不是錯誤）。"""
    data = load_record(root)
    rows = []
    for mat, calcs in sorted(data['materials'].items()):
        if material is not None and mat != material:
            continue
        for cid, calc_entry in sorted(calcs.items()):
            if calc_id is not None and cid != calc_id:
                continue
            for name, entry in sorted(calc_entry.get('analyses', {}).items()):
                rows.append((mat, cid, name, entry))
    return rows
