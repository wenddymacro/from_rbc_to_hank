# 《从 RBC 到 HANK》复现文件 · Replication files for *From RBC to HANK*

许文立，澳门城市大学金融学院 · Wenli Xu, Faculty of Finance, City University of Macau · wlxu@cityu.edu.mo

公开仓库 / Public repository: <https://github.com/wenddymacro/from_rbc_to_hank>

重新计算书中全部模型、插图和数值表。[中文](#中文) · [English](#english)

## 中文

### 三步复现

1. **运行模型。** 需要 [Dynare](https://www.dynare.org) 7，以及 MATLAB 或 GNU Octave。在 MATLAB 或 Octave 中：

   ```matlab
   addpath('/path/to/dynare/matlab')   % Dynare 7 的 matlab 文件夹
   cd('/path/to/replication')
   run_all                             % 全部 73 种方案；run_all ch04 只运行第 4 章
   ```

   结果存入 `results/`，并逐项与 `reference/` 中的随书结果比较；相对差超过 1e-4 时显示“不一致”。

2. **画图。** 需要 Python 3.9 以上：`python3 -m pip install -r requirements.txt`，然后

   ```bash
   python3 python/figures.py
   ```

   55 张图的中英文版存入 `figures/zh` 与 `figures/en`。只画一张时加上图名，例如 `python3 python/figures.py f04_irf`；加 `--png` 另存 PNG。

3. **核对数字。**

   ```bash
   python3 python/tables.py
   ```

   复算 6 张数值表、案例的输入值和正文引用的主要数字，共 448 个，逐个与书上印出的数字比较。加 `--all` 列出每一个。

第 2、3 步优先读取 `results/`，没有时读取 `reference/`，所以不装 Dynare 也能做。Windows 上把 `python3` 换成 `python`。

多个进程同时运行，约快一倍以上：

```bash
python3 python/run.py --dynare <含 matlab 子文件夹的 Dynare 目录>                                      # Octave
python3 python/run.py --dynare <Dynare 目录> --program <MATLAB 目录>/bin/matlab --lang zh   # MATLAB
```

### 文件夹

| 位置 | 内容 |
|---|---|
| `run_all.m`、`variants.csv` | 一次运行全书模型的程序；73 种方案的名称、文件、选项、所在小节与说明 |
| `dynare/zh`、`dynare/en` | 42 个模型文件与 2 个稳态程序，注释分别为中文和英文，代码相同 |
| `dynare/src` | 以上两套的双语源文件，注释写作“中文 \|\| English”。要改代码请改这里，再运行 `python3 python/run.py --split` |
| `data` | 事实图、案例和正文所用的数据；`fetch.py` 重新下载 |
| `python` | `figures.py` 画图，`tables.py` 核对数字，`run.py` 并行运行，`store.py` 供前两者读取结果；`check.py`、`households.py` 见下 |
| `reference` | 作者用 Dynare 7.1 与 Octave 11 算出的结果，以及第 11、12 章的家庭统计 `households.json` |
| `workshop` | 可导入“[宏观模型工坊](https://www.infsum.com/zh/products/macroforge/workbench)”的配置，用法见书的附录 H |
| `results`、`figures` | 运行后生成 |

`check.py`（把 Dynare 结果与工坊求解器比较）和 `households.py`（重算 `households.json`）要调用工坊求解器的 Python 源码，本仓库不含，供作者维护时使用；运行时用环境变量 `MACROFORGE` 指明源码所在的文件夹。画图与核对用到的家庭统计已存入 `reference`，其余程序不依赖本文件夹以外的文件。

### 实测

2026 年 12 月，macOS，Dynare 7.1：

| 软件 | 依次运行 | 四个进程同时运行 | 与 `reference` 的最大相对差 |
|---|---|---|---|
| MATLAB R2021a | 约 5 分钟 | 100 秒 | 2.1e-5 |
| GNU Octave 11 | 约 10 分钟 | 247 秒 | 0 |

2.1e-5 出现在附录 D 的中间品模型 `alt_materials`，它的变量数量级相差很大；其余方案都不超过 7.5e-8。

第 1 至 10 章与附录的代码只用到基本功能，第 11、12 章必须用 Dynare 7。若提示无法识别 `num_procs`，说明 Dynare 中没有适合当前软件的 MEX 文件：Homebrew 安装的 Dynare 只供 Octave 使用，MATLAB 请用官网的安装包。电脑上装有几个版本时，先运行 `restoredefaultpath`，再加入 Dynare 7。

## English

### Three steps

1. **Run the models.** You need [Dynare](https://www.dynare.org) 7 and either MATLAB or GNU Octave. In MATLAB or Octave:

   ```matlab
   addpath('/path/to/dynare/matlab')   % the matlab folder of Dynare 7
   cd('/path/to/replication')
   run_all                             % all 73 variants; run_all ch04 runs Chapter 4 only
   ```

   Results go to `results/` and are compared item by item with the author's results in `reference/`. A relative difference above 1e-4 is reported as DIFFERS.

2. **Draw the figures.** With Python 3.9 or later, run `python3 -m pip install -r requirements.txt` and then

   ```bash
   python3 python/figures.py
   ```

   The 55 figures are saved in Chinese and English in `figures/zh` and `figures/en`. Add a name to draw one figure, for example `python3 python/figures.py f04_irf`, and `--png` for PNG copies.

3. **Check the numbers.**

   ```bash
   python3 python/tables.py
   ```

   This recomputes the six tables of results, the inputs of the case studies and the main numbers quoted in the text, 448 in all, and compares each with the number printed in the book. Add `--all` to list every one. The program prints its messages in Chinese: 相符 means that the number agrees, and ✗ marks one that does not.

Steps 2 and 3 read `results/` first and fall back on `reference/`, so they also work without Dynare. On Windows, type `python` instead of `python3`.

To run several processes at once, which takes less than half the time:

```bash
python3 python/run.py --dynare <Dynare folder that contains matlab>                                    # Octave
python3 python/run.py --dynare <Dynare folder> --program <MATLAB folder>/bin/matlab --lang en   # MATLAB
```

### Folders

| Location | Contents |
|---|---|
| `run_all.m`, `variants.csv` | program that runs every model; name, file, options, section and description of the 73 variants |
| `dynare/zh`, `dynare/en` | 42 model files and 2 steady-state programs, with Chinese or English comments and identical code |
| `dynare/src` | bilingual sources of both, with comments written as “中文 \|\| English”. Edit these, then run `python3 python/run.py --split` |
| `data` | data for the figures, the cases and the text; `fetch.py` downloads them again |
| `python` | `figures.py` draws, `tables.py` checks numbers, `run.py` runs in parallel, `store.py` reads results for the first two; for `check.py` and `households.py` see below |
| `reference` | the author's results from Dynare 7.1 and Octave 11, and the household statistics of Chapters 11 and 12 in `households.json` |
| `workshop` | configurations for [MacroForge](https://www.infsum.com/zh/products/macroforge/workbench), explained in Appendix H of the book |
| `results`, `figures` | created when you run the code |

`check.py`, which compares the Dynare results with MacroForge's own solver, and `households.py`, which recomputes `households.json`, call the Python source of that solver, which is not in this repository. They are for the author's use and find the source through the environment variable `MACROFORGE`. The household statistics used by the figures and checks are stored in `reference`, and nothing else depends on files outside this folder.

### Tested with

December 2026, macOS, Dynare 7.1:

| Software | One after another | Four processes | Largest relative difference from `reference` |
|---|---|---|---|
| MATLAB R2021a | about 5 minutes | 100 seconds | 2.1e-5 |
| GNU Octave 11 | about 10 minutes | 247 seconds | 0 |

The 2.1e-5 comes from `alt_materials`, the model with intermediate goods in Appendix D, whose variables differ greatly in magnitude; no other variant exceeds 7.5e-8.

Chapters 1 to 10 and the appendices use basic features only; Chapters 11 and 12 require Dynare 7. If `num_procs` is not recognized, Dynare has no MEX files for the program you are using: the Homebrew version is built for Octave only, so install Dynare from its website for MATLAB. If several versions are installed, run `restoredefaultpath` before adding Dynare 7.

## 对照表 · What produces what

括号中是该文件的方案数，各方案的选项见 `variants.csv`。插图由 `figures.py` 中的同名函数画出，数值表由 `tables.py` 复算。The number in brackets is the number of variants of a file; their options are in `variants.csv`. Each figure is drawn by the function of the same name in `figures.py`, and the tables of results are recomputed in `tables.py`.

| | 模型文件 / Model files | 插图 / Figures | 数值表 / Tables |
|---|---|---|---|
| 第 1 章 / Ch. 1 | `ch01_rbc`、`ch01_japan`（2） | 1.1 `f01_cycle`<br>1.2 `f01_irf`<br>1.3 `f01_japan` | 1.1、1.4 |
| 第 2 章 / Ch. 2 | `ch02_frictions`、`ch02_china` | 2.1 `f02_irf`<br>2.2 `f02_invest`<br>2.3 `f02_china` | — |
| 第 3 章 / Ch. 3 | `ch03_nk`、`ch03_fed`（2） | 3.1 `f03_irf`<br>3.2 `f03_compare`<br>3.3 `f03_data`<br>3.4 `f03_fed` | — |
| 第 4 章 / Ch. 4 | `ch04_wages`、`ch04_spain`（4） | 4.1 `f04_data`<br>4.2 `f04_irf`<br>4.3 `f04_spain` | — |
| 第 5 章 / Ch. 5 | `ch05_fiscal`、`ch05_vat`（3） | 5.1 `f05_debt`<br>5.2 `f05_irf`<br>5.3 `f05_vat` | 5.1 |
| 第 6 章 / Ch. 6 | `ch06_banks`、`ch06_crisis`（2） | 6.1 `f06_data`<br>6.2 `f06_irf`<br>6.3 `f06_crisis` | 6.3 |
| 第 7 章 / Ch. 7 | `ch07_open`、`ch07_tariff`（2） | 7.1 `f07_data`<br>7.2 `f07_irf`<br>7.3 `f07_tariff` | — |
| 第 8 章 / Ch. 8 | `ch08_climate`、`ch08_ets`（3） | 8.1 `f08_data`<br>8.2 `f08_irf`<br>8.3 `f08_ets` | 8.3 |
| 第 9 章 / Ch. 9 | `ch09_tank`（2）、`ch09_rebate` | 9.1 `f09_irf`<br>9.2 `f09_transfer`<br>9.3 `f09_data`<br>9.4 `f09_rebate` | — |
| 第 10 章 / Ch. 10 | `ch10_thank`（3）、`ch10_savings` | 10.1 `f10_irf`<br>10.2 `f10_risk`<br>10.3 `f10_savings` | — |
| 第 11 章 / Ch. 11 | `ch11_hank1`、`ch11_payments` | 11.1 `f11_household`<br>11.2 `f11_split`<br>11.3 `f11_saving`<br>11.4 `f11_payments` | — |
| 第 12 章 / Ch. 12 | `ch12_hank2`、`ch12_mortgage` | 12.1 `f12_household`<br>12.2 `f12_split`<br>12.3 `f12_compare`<br>12.4 `f12_mortgage` | 12.1 |
| 附录 C / App. C | `alt_rotemberg`、`alt_largeshock`（4）、`alt_kimball`、`alt_indexation`、`alt_gap`（2） | C.1 `f20_rotemberg`<br>C.2 `f21_prices`<br>C.3 `f22_gap` | — |
| 附录 D / App. D | `alt_habits`（2）、`alt_publicgood`（2）、`alt_capital`、`alt_utilisation`（2）、`alt_materials`（3）、`alt_money`（4） | D.1 `f23_habits`<br>D.2 `f24_public`<br>D.3 `f25_capital`<br>D.4 `f26_utilisation`<br>D.5 `f27_materials`<br>D.6 `f28_money` | — |
| 附录 E / App. E | `alt_growth`、`alt_world`（3）、`alt_trade`、`alt_cbam`（3） | E.1 `f29_growth`<br>E.2 `f30_world`<br>E.3 `f31_trade`<br>E.4 `f32_cbam` | — |
| 附录 F / App. F | `alt_macropru`（2）、`alt_carbon`（2） | F.1 `f33_macropru`<br>F.2 `f34_carbon` | — |

其余的表是方程、参数或文献的清单，不含计算结果。The remaining tables list equations, parameters or references and contain no results.

## 数据来源 · Data

`data/*.csv` 都是 `series,date,value` 三列。全部来自可公开访问的网站，2026 年 12 月下载；统计机构会修订数据，重新下载后数字可能略有变化。All files have the columns `series,date,value`. They were downloaded in December 2026 from public websites. Statistical offices revise their data, so a new download may change some numbers slightly.

| 文件 / File | 内容 / Contents | 来源 / Source |
|---|---|---|
| `us_macro` | 美国国民账户、工时、工资、物价、联邦基金利率 / US national accounts, hours, wages, prices, federal funds rate | FRED |
| `us_credit`、`us_debt` | Baa 利差、美联储总资产、联邦债务占产出 / Baa spread, Federal Reserve assets, federal debt to GDP | FRED |
| `us_income`、`us_wealth`、`us_wages` | 可支配收入与储蓄率、财富份额（分配金融账户）、雇佣成本指数 / disposable income and saving rate, wealth shares (DFA), employment cost index | FRED |
| `trade` | 美国自中国进口、人民币汇率 / US imports from China, yuan exchange rate | FRED |
| `japan` | 日本产出、资本、就业、工时（Penn World Table）/ output, capital, employment and hours in Japan | FRED |
| `japan_pop`、`trade_open`、`carbon`、`carbon_total`、`china_capital` | 工作年龄人口、贸易占比、排放强度与总量、资本形成率 / working-age population, trade shares, emissions and their intensity, capital formation | World Bank WDI |
| `euro_*` | 西班牙、德国、希腊的产出、失业率、工资、物价 / output, unemployment, wages and prices in Spain, Germany and Greece | Eurostat |

两张图中的中国数据直接写在 `figures.py` 里，来自国家统计局：`f02_china` 的三大需求对增长的拉动，`f10_savings` 的人均可支配收入与消费支出之差占收入的比重。Two figures contain Chinese data typed into `figures.py`, from the National Bureau of Statistics: contributions to growth in `f02_china`, and one minus the ratio of consumption to disposable income per person in `f10_savings`.
