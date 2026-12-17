# VASP 計算結果整理與比較工具

依「使用者需求規格書／軟體需求規格書」實作的 Python 3 CLI 工具，以 `dielectric_constant.py` 為基礎。

## 安裝與執行（Windows）

```
python -m pip install numpy matplotlib
python main.py --root C:\PythonProjects\materials
```

未指定 `--root` 時，依序尋找環境變數 `VASP_MATERIALS`、程式旁、程式上一層、目前目錄的 `materials`。
需要 Python 3.8+。使用標準函式庫、numpy 與 matplotlib（能帶與繪圖需要），沒有用 pandas / pymatgen。

## 資料夾結構

```
materials/
├── analysis_record.json            # 集中式分析紀錄
├── comparison_results/<比較名稱>/  # 跨計算比較輸出
├── BeO/PBE/{ele,ion,bandstructure}/  # 一般計算（bandstructure 為能帶計算，選用）
└── ZnO/PBE/ENCUT400/{ele,ion}/     # 含額外條件（ENCUT 層不是必要的）
```

有效計算目錄 = 其下有 `ele`/`ion`（或別名 electronic/electron、ionic）子資料夾，或直接有 OUTCAR/vasprun.xml/CONTCAR。
每組計算的輸出放在自己的 `analysis_results/` 下：`dielectric`、`properties`、`bandstructure`。

## 選單流程

1. 單組分析 / 批次分析：先選計算目錄並確認，之後在「分析功能」選單間切換不需重選（返回主選單才清除）。
2. 結果比較：選多組計算與比較項目，缺資料時可當場重新擷取，輸出 CSV 與長條圖／折線圖（ENCUT 這類數值條件）。
3. 分析紀錄查詢：看各分析的狀態、時間、輸出位置。

## 重要設計決定

- **ION 靜態介電常數**只讀 `ion/OUTCAR` 的 `MACROSCOPIC STATIC DIELECTRIC TENSOR IONIC CONTRIBUTION`（最後一組完整 3×3），
  不讀 epsilon / epsilon_rpa，也不用 `ion/vasprun.xml` 備援。
- **總介電常數** = ε_ion + ε_ele（ELE 實部第一筆的三方向平均）。E0 不是 0 eV 時在報告中明確警告為零頻近似。
- **多個 dielectricfunction 區塊**無法唯一辨識時不任意挑選：互動模式詢問，非互動模式回報 partial、不算總介電常數。全部區塊仍完整寫入 DAT。
- **能隙只取自能帶計算**（`bandstructure/` 內的 POSCAR 或 CONTCAR、EIGENVAL、KPOINTS(Line-mode)、OUTCAR），沿用 `bandstructure.py` 的判定：非自旋極化且 NELECT/2 為整數時以 NELECT/2 決定價帶數，否則用 EIGENVAL 佔據數。能隙是沿所用 k 路徑的結果。執行「能帶結構」會輸出 `analysis_results/bandstructure/band_structure.png`、`band_gap.csv`、`band_structure_summary.txt`，並自動把能隙寫進材料性質的 TXT/CSV（若材料性質已分析過就同步更新，否則下次執行材料性質時帶入）。不再從 ele/ion 讀能隙。
- **總能量**取 `e_fr_energy`（free energy TOTEN），vasprun.xml 優先、OUTCAR 備援；**晶格**取 CONTCAR，其次 vasprun.xml 的 finalpos。
- **不同計算階段不混用**：性質來源階段優先順序為 計算根目錄 → ele → ion；來源不同階段或數值互相矛盾時會寫入備註與報告。
- JSON 只記錄狀態與位置；比較時讀各計算的 `properties.csv` / `dielectric_values.csv`。來源檔比 CSV 新時提示過時。
- 分析失敗不寫檔、不刪除先前成功的輸出；JSON 檔損毀時拒絕寫入，並以暫存檔＋`os.replace` 安全更新。

## 測試

```
python tests/make_demo_data.py demo/materials      # 產生合成資料，可直接用 --root 試用
python -m unittest discover tests -v               # 對應 AC-01 ~ AC-09
```

測試資料是依 VASP 格式手寫的假資料，**尚未用真實 VASP 輸出驗證**，請先用自己的一兩組真實計算核對數值。
