"""執行分析並更新 JSON 紀錄（FR-05、FR-06）。

單一計算或單一分析失敗只會回傳 failed 結果，不會影響其他計算（NFR-03）。
"""

from . import STATUS_FAILED, STATUS_SUCCESS
from . import bandstructure, dielectric, properties, records

ANALYSES = ('dielectric', 'properties', 'bandstructure')


def run_analysis(calc, kind, record_root, dielectric_opts=None, properties_opts=None,
                 bandstructure_opts=None):
    """執行一項分析、更新紀錄，回傳 result dict。

    record_root：materials 目錄（analysis_record.json 所在處）。
    result['record_error'] 在紀錄無法更新時才會出現。
    """
    try:
        if kind == 'dielectric':
            result = dielectric.analyze_dielectric(calc, **(dielectric_opts or {}))
        elif kind == 'bandstructure':
            result = bandstructure.analyze_bandstructure(calc, **(bandstructure_opts or {}))
        elif kind == 'properties':
            result = properties.analyze_properties(calc, **(properties_opts or {}))
        else:
            raise ValueError('未知的分析類型：{}'.format(kind))
    except Exception as error:   # noqa: BLE001 - 保證單筆失敗不影響其他分析
        result = {'type': kind, 'status': STATUS_FAILED, 'data': {}, 'files': [],
                  'output_dir': calc.output_dir(kind),
                  'messages': ['未預期的錯誤：{} ({})'.format(error, type(error).__name__)]}

    message = None
    if result['status'] != STATUS_SUCCESS and result['messages']:
        message = '；'.join(result['messages'])
    try:
        records.update_record(record_root, calc.material, calc.calc_id, kind,
                              result['status'], calc.record_output_path(kind), message)
    except records.RecordError as error:
        result['record_error'] = str(error)

    # 能隙更新後，若材料性質已分析過，就重新整理其 TXT/CSV，使能隙整合進去
    if kind == 'bandstructure' and result['status'] != STATUS_FAILED \
            and (calc.output_dir('properties') / 'properties_summary.txt').is_file():
        result['properties_refresh'] = run_analysis(calc, 'properties', record_root,
                                                    properties_opts=properties_opts)
    return result
