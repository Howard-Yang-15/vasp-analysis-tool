"""VASP 計算結果整理與比較工具。

模組分工（NFR-04）：
    discovery   資料夾探索與選擇（FR-01）
    parsers     VASP 輸出檔低階解析（vasprun.xml / OUTCAR / CONTCAR / INCAR）
    dielectric  介電常數分析（FR-02-1 ~ FR-02-3）
    properties  總能量、晶格常數；能隙整合自 bandstructure（FR-02-4）
    bandstructure 能帶結構：能隙與 band_structure.png
    reports     TXT 報告輸出（FR-02-5）
    compare     跨計算比較與匯出（FR-03、FR-04）
    records     集中式 JSON 分析紀錄（FR-06）
    runner      執行分析並更新紀錄（FR-05）
"""

STATUS_SUCCESS = 'success'
STATUS_PARTIAL = 'partial'
STATUS_FAILED = 'failed'
