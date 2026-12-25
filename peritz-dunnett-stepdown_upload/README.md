# Peritz test and Dunnett step-down test in R

An R script for step-down multiple comparisons of group means, based on the closed testing procedure:

- **Peritz test**: all pairwise comparisons
- **Dunnett step-down test**: each group versus a control group


日本語の説明は[下](#日本語)にあります。

## Methods

Each test is run with three approaches, both one-sided and two-sided. All results are always reported; the script does not choose a method from the result of the variance tests.

| Name in output | Approach | Variance |
|---|---|---|
| `pooled` | Parametric | Pooled variance |
| `welch` | Welch type (Games-Howell / Dunnett T3 type) | Not pooled |
| `rank` | Rank-based (Steel-Dwass / Steel type) | Nonparametric |

Descriptive statistics, tests of equal variance and normality, and overall tests (ANOVA, Welch ANOVA, Kruskal-Wallis) are also reported.

## Files

| File | Description |
|---|---|
| `peritz_dunnett_stepdown.R` | Main script |
| `verify_peritz_dunnett.R` | Verification script (215 checks) |
| `Input/` | Sample data; put your own data here |
| `Output/` | Results (created automatically) |

## Requirements

- R 4.2 or later is recommended, in a UTF-8 environment. Tested with R 4.3.3 on Linux.
- Optional packages:
  - `readxl` or `openxlsx` to read Excel files
  - `openxlsx` to write Excel results (without it, only CSV files are written)
  - `mvtnorm` for the verification script

```r
install.packages(c("readxl", "openxlsx", "mvtnorm"))
```

## Usage

Run the commands from the folder that contains the script.

```sh
Rscript peritz_dunnett_stepdown.R --input=sample_data.xlsx
```

Without `--input`, the script lists the files in `Input/` and asks which one to analyze.

In R or RStudio:

```r
setwd("path/to/peritz-dunnett-stepdown")
source("peritz_dunnett_stepdown.R")
```

Note: `source()` clears the objects in your current R workspace.

### Options

| Option | Description | Default |
|---|---|---|
| `--input=` | File name, part of a name, number in the list, or `all` | Ask |
| `--sheet=` | Excel sheet name or number | Ask or select automatically |
| `--control=` | Name of the control group (Dunnett) | First group |
| `--alpha=` | Familywise significance level | `0.05` |
| `--detail=TRUE` | Also output REGWQ and Newman-Keuls results and all subset tests | `FALSE` |
| `--outdir=` | Output folder | `Output` next to `Input` |
| `--prompt=never` | Never ask questions (for batch use) | `auto` |

## Input format

Excel (`.xlsx`, `.xlsm`) or text (`.csv`, `.tsv`, `.txt`) files with a header row. The layout is detected automatically.

| Layout | Format | Example |
|---|---|---|
| Wide | One column per group | `sample_data.xlsx` |
| Long | Column 1: group, column 2: value | `sample_data_long.csv` |
| Long, multiple variables | Column 1: group, columns 2 onward: one variable each | `sample_data_long_multi.csv` |

With multiple variables, each variable is analyzed separately. Multiplicity is controlled within each variable, not across variables. Each group needs at least two values, and up to 12 groups can be analyzed.

## Output

Results are saved in `Output/` as one Excel workbook (`multiple_comparison_*.xlsx`) and a folder of CSV files (`csv_*`). Sheet and column names are in Japanese.

| Sheet | Contents |
|---|---|
| `00_解析一覧` | Summary of the analysis |
| `01_記述統計` | Descriptive statistics |
| `02_等分散性検定` | Tests of equal variance |
| `03_正規性検定` | Tests of normality |
| `04_全体検定` | Overall tests |
| `P_<approach>_両側` / `P_<approach>_片側` | Peritz test, two-sided / one-sided |
| `D_<approach>_両側` / `D_<approach>_片側` | Dunnett step-down test, two-sided / one-sided |

Main columns:

| Column | Meaning |
|---|---|
| `比較` | Comparison |
| `有意差_Peritz` / `有意差` | Significant (`TRUE` / `FALSE`) |
| `調整p_Peritz` / `調整p` | **Multiplicity-adjusted p value. Report this value.** |
| `差` | Difference |
| `統計量_t` | Test statistic (absolute value) |
| `自由度` | Degrees of freedom |
| `比較値` / `比較値_全体` | Critical value |
| `参考p_Tukey` / `参考p_単一段階` | p value of the single-step test, for reference only |

The reference p value comes from a different (single-step) procedure. It can be above alpha even when the step-down test is significant.

One-sided results compare the absolute value of the statistic with a one-sided critical value, so they do not test a direction specified in advance. Use the two-sided results unless you have a specific reason not to.

## Verification

```sh
Rscript verify_peritz_dunnett.R
```

This compares critical values with reference tables and `mvtnorm`, compares test statistics with standard R functions, and checks that the adjusted p values agree with the decisions. It takes a few minutes and should end with `PASS = 215 ,  FAIL = 0`.

## Citation

If you use this code, please cite the paper above and the archived version:

> Tadaaki Nakajima. peritz-dunnett-stepdown (v5.0.0).

## License

See [LICENSE](LICENSE).

---

## 日本語

Peritz検定（全対比較）とDunnettの逐次棄却検定（対照群との比較）を行うRスクリプトです。併合分散・Welch型・順位の3つの方法について、両側と片側の結果をすべて出力します。

1. 解析するExcelまたはCSVファイルを `Input` フォルダに入れます。
2. スクリプトのあるフォルダで次を実行します。

   ```sh
   Rscript peritz_dunnett_stepdown.R --input=ファイル名 --control=対照群の名前
   ```

3. 結果は `Output` フォルダに保存されます。`P_` で始まるシートがPeritz検定、`D_` で始まるシートがDunnettの逐次棄却検定です。

論文には `調整p` の値を記載してください。`参考p` は別の手法（単一段階）による参考値です。`--control` を省略すると、最初の群が対照群になります。
