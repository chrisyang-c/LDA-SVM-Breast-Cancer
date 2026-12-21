# 期中作業：乳癌良性與惡性分類（LDA、QDA、SVM）

輔仁大學 企業管理學系　412383072 楊震岳｜機器學習 期中作業（2026/10/20）

以乳房腫塊細胞核的 30 項影像量化特徵，預測良性（B）或惡性（M，陽性）。先做分層切分與 PCA（5 個主成分），再比較 LDA、QDA、Linear SVM、RBF-SVM 在同一份 115 筆獨立測試集上的表現（R）。

## 檔案

| 檔案 | 內容 |
|---|---|
| `412383072_楊震岳_乳癌分類期中報告.pdf` | 期中書面報告（5 頁） |
| `01_analysis_LDA_QDA_SVM.R` | 主程式：資料檢查、分層切分、訓練集內前處理與 PCA、四個模型、指標與圖 |
| `00_install_packages.R` | 安裝 `MASS`、`e1071` |
| `data/HW01_Breast_Cancer_Data.csv` | 課程提供的 WDBC 資料（569 筆、30 個特徵） |
| `results/` | 三張圖、四個模型的指標與混淆矩陣（`model_metrics.csv`）、訓練／測試切分（`data_split.csv`）、完整文字輸出（`analysis_report.txt`，含 PCA 解釋比例與各模型混淆矩陣） |

## 執行

開啟 `HW01.Rproj`，第一次先 Source `00_install_packages.R`，再 Source `01_analysis_LDA_QDA_SVM.R`，結果寫入 `results/`。

## 分析流程

1. **切分**：`set.seed(20261018)`，B、M 兩類各抽 80% 為訓練集 → 訓練 454 筆、測試 115 筆。
2. **前處理**：只用訓練集估計填補值、標準化參數與 PCA 方向；測試集沿用。保留 5 個主成分（累積解釋 84.54%）。
3. **模型**：LDA、QDA、Linear SVM（cost = 1）、RBF-SVM（cost = 1、gamma = 0.2），參數沿用範例，未以測試集調參。

## 結果（115 筆測試，M 為陽性）

| 模型 | Accuracy | Sensitivity | Specificity | Precision | F1 | FN | FP |
|---|---|---|---|---|---|---|---|
| LDA | 98.26% | 95.35% | 100.00% | 100.00% | 97.62% | 2 | 0 |
| QDA | 98.26% | 97.67% | 98.61% | 97.67% | 97.67% | 1 | 1 |
| Linear SVM | 98.26% | 97.67% | 98.61% | 97.67% | 97.67% | 1 | 1 |
| RBF-SVM | 98.26% | 95.35% | 100.00% | 100.00% | 97.62% | 2 | 0 |

- 四個模型正確率相同，但錯誤型態不同：LDA、RBF-SVM 的兩筆錯誤都是**漏判惡性**；QDA、Linear SVM 各一筆漏判、一筆誤報。
- 高度相關特徵（如 mean_radius 與 mean_perimeter，r = 0.9979）會讓 QDA 的共變異數矩陣接近奇異；降到 5 個主成分後，類內條件數由十萬級降到 10 以下。
- 只有一次固定切分、43 筆惡性樣本，模型間差一筆就差 2.33 個百分點，結論僅限於本資料。

## 資料來源

Wolberg, W., Mangasarian, O., Street, N., & Street, W. (1993). *Breast Cancer Wisconsin (Diagnostic)*. UCI Machine Learning Repository. https://doi.org/10.24432/C5DW2B（CC BY 4.0）。資料不含病患識別碼。本分析僅供統計學習練習，不可用於臨床診斷。
