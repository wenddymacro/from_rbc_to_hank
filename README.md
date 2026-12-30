# 从 RBC 到 HANK · From RBC to HANK

**用搭积木的方法学习动态随机一般均衡模型**
**Building Dynamic Stochastic General Equilibrium Models Block by Block**

许文立，澳门城市大学金融学院 · Wenli Xu, Faculty of Finance, City University of Macau · wlxu@cityu.edu.mo

[中文](#中文) · [English](#english)

## 中文

本仓库公开《从 RBC 到 HANK》的中英文版全书、复现代码与数据，以后的更新也在这里发布。全书从实际经济周期模型出发，每章加一块积木，依次加入投资摩擦、粘性价格与工资、财政、银行、开放经济和气候，最后到两资产的异质性家庭模型。中英文两版的公式、数字、图表和代码相同，故事与典故各取所宜。

| 内容 | 位置 |
|---|---|
| 中文版 PDF | [`从RBC到HANK.pdf`](从RBC到HANK.pdf) |
| 英文版 PDF | [`From-RBC-to-HANK.pdf`](From-RBC-to-HANK.pdf)，也可从 [SSRN](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7880598) 下载 |
| 全部复现代码、数据与结果 | [`replication/`](replication/README.md) |
| 其中的 Dynare 模型文件 | 中文注释 [`replication/dynare/zh`](replication/dynare/zh)，英文注释 [`replication/dynare/en`](replication/dynare/en) |
| 其中的数据 | [`replication/data`](replication/data)，来源见[复现说明](replication/README.md#数据来源--data) |
| 正文的双语 LaTeX 源文件 | [`src/`](src) |
| 编译 PDF、核对方程表的程序 | [`tools/`](tools) |
| 网页版的生成程序，中英文切换，代码可在浏览器中运行 | [`web/`](web) |

### 复现书中结果

点击页面上方的 “Code → Download ZIP”，或者

```bash
git clone https://github.com/wenddymacro/from_rbc_to_hank.git
```

只用 `replication` 一个文件夹就够了。运行模型需要 [Dynare](https://www.dynare.org) 7 和 MATLAB 或 GNU Octave；画图与核对数字需要 Python，不装 Dynare 也能做。做法见[复现说明](replication/README.md)。

### 修改书稿

编译需要带 XeLaTeX、biber 的 TeX，字体用 macOS 自带的宋体、黑体、楷体和 Menlo。改了模型以后，在仓库根目录依次运行：

```bash
python3 -B replication/python/run.py --dynare <Dynare 目录>   # 运行模型，存入 results/，并与 reference/ 比较
python3 -B replication/python/tables.py                       # 核对书上印出的数字
python3 -B tools/check_model.py                               # 核对各章“完整模型”的方程表与代码（次序、编号、名称、方程）
python3 -B replication/python/figures.py                      # 插图；编译前至少运行一次
python3 -B tools/build.py                                     # 两本 PDF
```

改完后重新生成网页版：

```bash
python3 -B web/make.py --figures --zip    # 生成 site/ 与 网页版.zip；插图没有变化时可省去 --figures
python3 -B web/check_run.py               # 网页求解器与 reference/ 中的 Dynare 结果逐个比较
python3 -B web/check_text.py              # 网页文字、编号、文献与 PDF 逐段比较，另需 pypdf
```

- 模型改动是有意的，`run.py` 就会报告与 `reference/` 不一致。核对无误后，把 `results/` 中的文件复制到 `reference/`，并更新正文与 `tables.py` 中的数字。
- 只运行一部分时加文件名前缀，例如 `run.py … alt_world`、`tables.py 4 E`。只编译一章：`build.py zh --only ch05 --fast`。
- 正文用整行 `%%zh`、`%%en`、`%%` 切换语言，公式两种语言共用。各章在 `src/ch01.tex` 至 `src/ch12.tex`，附录 A、B 在 `src/app.tex`，C–F 在 `src/alt1.tex` 至 `src/alt4.tex`，G、H 在 `src/app2.tex`。
- 模型代码只改 `replication/dynare/src/`，注释写作“中文 || English”，由 `run.py` 拆成 `zh` 与 `en`。每个 `.mod` 与 `.m` 文件开头都有统一的说明与作者信息，新增文件时请照样写，并在 `variants.csv` 中加一行。
- `replication/python/check.py` 把 Dynare 结果与[宏观模型工坊](https://www.infsum.com/zh/products/macroforge/workbench)的求解器逐个响应比较，`households.py` 重算第 11、12 章的家庭统计。两者要用工坊的 Python 源码，本仓库不含，供作者维护时使用；源码所在的文件夹用环境变量 `MACROFORGE` 指明。

### 网页版

`web/make.py` 由同一套源文件生成静态网站，每种语言 24 页。生成需要 Node.js；打开 `site/index.html` 就能看，不需要服务器，也不需要联网。

- 两种语言的页面同名，小节、公式、图表的锚点相同，切换语言后停在同一处。
- 代码在读者的浏览器中运行，不用 Dynare：`static/dynare.js` 读取 `.mod` 文件并求解，`static/matlab.js` 执行其中的 MATLAB 语句，`static/hank.js` 求解第 11、12 章的家庭部门。它们只支持书中用到的写法：一阶近似、理论矩和完全预期路径。
- `check_run.py` 运行 `variants.csv` 中的 73 种方案，任一结果与 Dynare 的相对差超过 1e-4 就报错。各方案的最大差别写入 `checked.json`，网页运行后显示的核对结果取自这里。

### 许可

- **代码**（`replication` 中的程序与模型文件、`tools`、`web`）：[Apache License 2.0](LICENSE)。
- **书的正文、插图与 PDF**（`src` 与两个 PDF）：© 2026 许文立，保留所有权利，不在 Apache 许可范围内。欢迎阅读、教学引用和链接到本仓库；转载、改编或出版请先联系作者。
- **数据**：版权与使用条款属于各原始来源，见[数据来源](replication/README.md#数据来源--data)。
- **第三方组件**：KaTeX 用 MIT 许可（[`web/static/math/LICENSE`](web/static/math/LICENSE)），Libertinus 字体用 SIL Open Font License（[`web/static/fonts/OFL.txt`](web/static/fonts/OFL.txt)）。

## English

This is the public repository of *From RBC to HANK*: both editions of the book, the replication code and the data. Updates will appear here. The book starts from the real business cycle model and adds one block per chapter: investment frictions, sticky prices and wages, fiscal policy, banks, the open economy and the climate, ending with a heterogeneous-household model with two assets. The Chinese and English editions share their equations, numbers, figures and code, but each tells its own stories.

| Contents | Location |
|---|---|
| English edition, PDF | [`From-RBC-to-HANK.pdf`](From-RBC-to-HANK.pdf), also on [SSRN](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7880598) |
| Chinese edition, PDF | [`从RBC到HANK.pdf`](从RBC到HANK.pdf) |
| All replication code, data and results | [`replication/`](replication/README.md#english) |
| Dynare model files | English comments in [`replication/dynare/en`](replication/dynare/en), Chinese in [`replication/dynare/zh`](replication/dynare/zh) |
| Data | [`replication/data`](replication/data); for sources see the [replication README](replication/README.md#数据来源--data) |
| Bilingual LaTeX sources of the text | [`src/`](src) |
| Programs that build the PDFs and check the equation tables | [`tools/`](tools) |
| Generator of the web edition, in both languages, with code that runs in the browser | [`web/`](web) |

### Reproducing the results

Choose “Code → Download ZIP” at the top of this page, or run

```bash
git clone https://github.com/wenddymacro/from_rbc_to_hank.git
```

The folder `replication` is all you need. Running the models takes [Dynare](https://www.dynare.org) 7 and either MATLAB or GNU Octave. Drawing the figures and checking the numbers takes Python only and works without Dynare. See the [replication README](replication/README.md#english).

### Building the book

`tools/build.py` compiles both PDFs from `src/`. It needs a TeX distribution with XeLaTeX and biber, and the fonts Songti, Heiti, Kaiti and Menlo that come with macOS. Run `replication/python/figures.py` once beforehand to draw the figures. `web/make.py` generates the web edition in `site/`; it needs Node.js, and the result opens in any browser without a server. The commands are listed in the Chinese section above.

### Licence

- **Code** (programs and model files in `replication`, `tools` and `web`): [Apache License 2.0](LICENSE).
- **Text, figures and PDFs of the book** (`src` and the two PDFs): © 2026 Wenli Xu, all rights reserved; not covered by the Apache licence. You are welcome to read the book, cite it in teaching and link to this repository. Please contact the author before reprinting, adapting or publishing it.
- **Data**: subject to the terms of the original sources, listed in the [replication README](replication/README.md#数据来源--data).
- **Third-party components**: KaTeX under the MIT licence ([`web/static/math/LICENSE`](web/static/math/LICENSE)) and Libertinus fonts under the SIL Open Font License ([`web/static/fonts/OFL.txt`](web/static/fonts/OFL.txt)).
