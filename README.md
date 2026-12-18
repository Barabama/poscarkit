# POSCARKIT

**A toolkit for modeling VASP POSCAR files based on Sublattice Occupying Fractions (SOFs).**
**基于亚晶格占位分数 (SOFs) 的 VASP POSCAR 结构建模工具包.**

[![Version](https://img.shields.io/badge/version-0.11.0-blue)](./pyproject.toml)
[![Python](https://img.shields.io/badge/python-≥3.11-blue)](./pyproject.toml)
[![License](https://img.shields.io/badge/license-MIT-green)](./LICENSE)

---

## Features · 功能

| Feature · 功能 | Description · 描述 |
|---|---|
| Modeling · 建模 | Generate supercell and allocate atoms based on SOFs · 基于 SOFs 生成超胞并分配原子 |
| Import to Model · 导入建模 | Import SOFs from CSV/XLSX and run modeling · 从 CSV/XLSX 导入 SOFs 并运行建模 |
| Count CN · 配位数统计 | Coordination number & nearest-neighbor pair counting · 配位数和最近邻原子对统计 |
| Slice · 切片 | Slice structure normal to a Miller index · 沿晶面指数切片 |
| Slice to CountCN · 切片配位 | Slice then count CN per layer · 切片后逐层统计配位数 |
| Surface · 表面 | Generate asymmetric surface slabs from bulk POSCAR with vacuum and selective dynamics · 从体相 POSCAR 生成非对称表面 slab 模型（含真空层和选择性动力学约束） |
| Thermo · 热力学 | Calculate configurational entropy (Sconf) and Gibbs free energy (DeltaG) from SOF data + TDB · 从 SOF 数据和 TDB 热力学数据库计算构型熵和 Gibbs 自由能 |
| Supercell · 超胞 | Expand unit cell along basis vectors · 沿基矢方向扩展超胞 |
| Compare · 比较 | Diff two POSCAR files · 比较两个 POSCAR 文件 |
| Merge · 合并 | Combine multiple POSCARs into one · 合并多个 POSCAR 文件 |
| Separate · 分离 | Split a POSCAR by element, coordinate, or group · 按元素/坐标/分组分离 POSCAR |

---

## Quick Start · 快速开始

### Run executable · 运行可执行文件

```bash
POSCARKIT.exe                           # launch GUI · 启动图形界面
POSCARKIT.exe -p POSCAR.vasp -c config.toml
```

### Run from source · 从源码运行

```bash
git clone https://github.com/Barabama/POSCARKIT.git
cd poscarkit
pip install -e .
python main.py                          # no args → GUI · 无参数→图形界面
python main.py modeling --help          # with args → CLI · 带参数→命令行
```

---

## GUI · 图形界面

`python main.py` (no arguments) opens a Tkinter GUI window with sidebar navigation.
`python main.py`（无参数）打开 Tkinter 图形界面，左侧导航栏切换功能。

- **Sidebar · 侧边栏** (13 buttons · 13 个按钮): Config / Modeling / Import to Model / Slice to CountCN / Count CN / Slice / Surface / Thermo / Supercell / Compare / Merge / Separate / About
- **Form area · 表单区**: each function shows a parameter form pre-filled from `config.toml`
- **SOF editor · 占位编辑器**: Modeling form includes an inline SOF table (add/remove elements, real-time sum check)
- **Log area · 日志区**: real-time logging output at the bottom
- **Run in background · 后台运行**: tasks execute in a separate thread, UI stays responsive
- **Save Config · 保存配置**: button on the Config form to persist all settings to `config.toml`
- **Load from config · 从配置加载**: button on each form to reload the latest config values into the form
- Scrollable form area with draggable form/log divider · 表单区可滚动，表单/日志分隔线可拖拽

---

## CLI Commands · 命令行

```
poscarkit help                          # show help · 显示帮助
```

### Modeling · 建模

```bash
poscarkit modeling --poscar POSCAR.vasp --factors 3 3 3 --name my_model
poscarkit modeling --config config.toml --phase fcc --seeds 1 2 3
poscarkit modeling --config config.toml --phase fcc --enable-sqs --batch-size 4
```

#### SOF-SQS-v2 and matched controls · SOF-SQS-v2 与配对构型

`--enable-sqs` uses SOF-SQS-v2. Site groups come from the prototype geometry, so two groups can contain the same element. v2 rounds group occupancies jointly, then searches by swapping occupations within each group. Its pair objective also measures edges that cross groups. The default search uses 20,000 swap proposals per seed.

`--enable-sqs` 默认使用 SOF-SQS-v2。原型几何决定亚晶格归属，两组可以共用同一种元素。程序联合整数化后只在各组内部交换占位，同时优化组内和跨组的成对频率。每个种子默认尝试 20,000 次交换。输入支持 1–2 个位点组和 2–7 种目标元素。

```bash
poscarkit modeling --config config.toml --phase fcc --factors 2 2 4 \
  --enable-sqs --seeds 11 23 37 --name compare --compare-methods
```

- Add `--compare-methods` to produce ordinary SQS and SOF-shuffle alongside v2 for the same cell and integer total counts. v2 and SOF-shuffle also share the per-group counts and starting shuffle for each seed. The ordinary `sqsgenerator` backend uses its own RNG and search objective.
  加 `--compare-methods` 会输出普通 SQS、SOF-shuffle 和 v2，三组使用同一晶胞和总元素计数。v2 与 SOF-shuffle 还共享逐组计数和同一种子生成的初始排布。普通 SQS 由 `sqsgenerator` 用自己的随机流和目标搜索。
- Use `--strict-total-counts Al=48 Ti=14 Zr=2` to require those integer totals when the chosen supercell and allowed species support them. Use `--template site-template.json` to retain explicit site IDs, origin and TDB sublattice mapping. `--nneigh` defines cumulative directed neighbors per center. Ideal FCC defaults to `0 12 18 42 54` and B2 to `0 8 14`. For a small cell, select fewer complete shells if periodic self images are reported.
  `--strict-total-counts Al=48 Ti=14 Zr=2` 固定总计数，超胞容量和各组允许元素必须满足该请求。`--template site-template.json` 可保留显式位点编号、原点和 TDB 亚晶格映射。`--nneigh` 指定每个中心的累计有向近邻数。理想 FCC 默认 `0 12 18 42 54`，B2 默认 `0 8 14`。小胞遇到周期自像时可减少完整壳层或扩大超胞。
- Each run writes full-cell `*-sqs-v2-seed*.vasp`, a site template and a JSON manifest under `outdir/name`. The manifest contains readback counts, seeds, score units, runtime and the number of distinct configurations under symmetries that preserve the template groups. All atoms in the comparison POSCARs are free. To preserve results, use a new name or output directory for another run.
  在 `outdir/name` 下写出整胞 POSCAR、模板和 JSON 清单。清单记录回读计数、种子、分数单位、耗时以及按保持亚晶格标签的对称操作去重后的构型数。对照构型的所有原子均可移动。再次运行时用新的名称或输出目录以保留已有产物。

The score is a pair-frequency RMSE in percentage points. `S` fixes the integer composition of each group, and `R` fixes only the total composition. Both are finite-cell references. Pairs at distinct sites drawn from a fixed population use sampling without replacement. Scores are available for the full cell, the labelled groups, and the within-group and cross-group parts separately.

分数是成对频率的均方根误差，单位为百分点。有限胞参考 `S` 固定各组整数计数，`R` 只固定整胞计数。同一固定总体中的不同位点按无放回抽样处理。清单分别报告整胞、分组、组内和跨组误差。

For the legacy split outputs `*-sqsgen*.vasp` and `*-sof-integers.csv`, select `--enable-sqs --sqs-engine v1`. The GUI exposes the same engine choice, and the interactive menu reads `sqs_engine = "v1"` from its TOML config. Use v1 for scripts that consume the old paths or need legacy site-group layouts. The v1 source is archived at Git revision `05c348f`.

The pinned `sqsgenerator` v1 backend does not expose a random-seed control. Passing `--seeds` with v1 is rejected rather than implying reproducibility; omit seeds to run with the backend's default random behavior. Seeds remain supported for shuffle and SOF-SQS-v2.

旧脚本若依赖 `*-sqsgen*.vasp`、`*-sof-integers.csv` 或 v1 支持的位点组布局，可指定 `--enable-sqs --sqs-engine v1`。GUI 可选引擎，交互菜单从 TOML 读取 `sqs_engine = "v1"`。Git 版本 `05c348f` 保存了旧实现。

### Count CN · 配位数统计

```bash
poscarkit countcn --poscar POSCAR.vasp --name my_cn
poscarkit countcn --poscar POSCAR.vasp --cutoff-mult 1.2 --parallel 4
poscarkit countcn --poscar POSCAR.vasp --by-ase              # use ASE backend · 使用 ASE 后端
poscarkit countcn --poscar unitcell.vasp --pbc               # with PBC · 启用周期性边界
```

### Slice · 切片

```bash
poscarkit slice --poscar POSCAR.vasp --miller-index 1 1 1 --outdir output/
```

### Slice to Count CN · 切片后统计配位

```bash
poscarkit slice-to-countcn --poscar POSCAR.vasp --miller-index 1 1 1
poscarkit slice-to-countcn --poscar POSCAR.vasp --miller-index 1 1 1 --pbc
```

### Thermo · 热力学

```bash
poscarkit thermo --data sof_data.xlsx --tdb database.TDB --name my_thermo
poscarkit thermo --data sof_data.xlsx --tdb database.TDB --name my_thermo --outdir output/
```

### Import to Model · 导入建模

```bash
poscarkit import-to-model --csv tc_exps.csv --phase fcc -t 473 873 1273
poscarkit import-to-model --csv pandat-data.csv --phase fcc -t 873 -o print
poscarkit import-to-model --csv sof_data.csv --config config.toml --phase fcc -t 973 --enable-sqs
```

With `-o print`, one temperature returns a JSON object; multiple temperatures return one JSON array in request order.
`-o print` 指定一个温度时输出 JSON 对象；指定多个温度时按请求顺序输出一个 JSON 数组。

默认精确匹配温度，缺失时退出。仅 CLI/API 可显式选择 `--temperature-policy nearest`，等距多解会报错。
同温度多行须用 `--source-row 2` 等指定原始数据行（表头后的第一行为 1，TC 多表以 Y 表为准）。
`AL, NI` 与 `AL#2, NI#2` 属于不同亚晶格。JSON 的 `T` 是源温度，`provenance` 分列记录请求值、
实际值、策略、文件、工作表、原始行与列。`provenance` 的行号字段约定：`source_row` 与 `source_data_row`
均为表头之后从 1 开始的数据行号（与 `--source-row` 一致），`source_row_index` 为从 0 开始的数据行索引；
`source_file_line` 是 CSV/文本文件中的物理行号（表头占第 1 行，数据行 n 对应文件第 n+1 行），
XLSX 输入无物理行概念，记为 `null`。`thermo` 输出的 `source_row` 同样为从 1 开始的数据行号。
保存及建模模式写入 `.provenance.json`，已有结果不会覆盖。
文件名以 `p` 表示小数点，例如 `config_1000p9K_nearest_requested3500K.toml`。
跨工作表重温度无法唯一对齐时会拒绝导入。`thermo` 暂不支持 TDB 分段温度函数或参数。

普通建模使用 shuffle，`--enable-sqs` 默认使用 v2，`--sqs-engine v1` 按各位点组独立调用旧引擎。
v2 默认在有正 SOF 的各组计数向下或向上取整范围内，最小化组计数和整胞计数的平方偏差之和。
同分按组、元素顺序选字典序最大的计数，属于可复现的数值约定。严格总数使用固定边际分配。
候选等价只在单次模板内分组报告，所有输出都保留。

### Infer SOFs · 从结构反推占位

`poscarkit sof-infer` has two explicit methods. They never fall back to each other.
`poscarkit sof-infer` 提供两种显式方法，二者不会互相静默回退。

| Method · 方法 | Input · 输入 | Output · 输出 | Use when · 适用场景 |
|---|---|---|---|
| `basis` | Cubic FCC POSCAR/CONTCAR, plus `--origin`/`--basis-offset` or `--reference-poscar` for absolute labels | Relative `cluster_0..cluster_3`, or absolute `1a`/`3c` when an origin source is supplied | Large disordered/thermally displaced FCC supercells where no explicit template exists |
| `template` | POSCAR/CONTCAR plus a versioned `SiteTemplate` JSON with explicit `origin` and site/group mapping | Group counts and fractions, optional target differences | Non-cubic cells, multi-site templates, or when group/site identity must be preserved |

```bash
poscarkit sof-infer --method basis --input CONTCAR --origin 0.125 0 0
poscarkit sof-infer --method basis --input CONTCAR --reference-poscar ideal.vasp
poscarkit sof-infer --method template --input CONTCAR --template site-template.json --target target-sof.json
```

The basis method assigns each atom to the nearest FCC basis site with periodic minimum-image distances and reports thermal displacement statistics. Absolute CALPHAD `1a`/`3c` labels are not recoverable from coordinates alone after an arbitrary translation: without `--origin`, `--basis-offset`, or `--reference-poscar` the report contains relative `cluster_0..cluster_3` labels and a warning. `--require-origin` rejects that case instead. The basis method accepts only cubic FCC supercells and points non-cubic cells to `--method template`.
基点法按周期最小镜像距离把原子归属到最近的 FCC 基点，并报告热位移统计。任意整体平移后，单凭坐标无法恢复 CALPHAD 的绝对 `1a`/`3c` 标签：未提供 `--origin`、`--basis-offset` 或 `--reference-poscar` 时，报告只给相对 `cluster_0..cluster_3` 标签并给出警告；`--require-origin` 则直接拒绝。基点法仅支持立方 FCC 超胞，非立方晶胞会提示改用 `--method template`。

Basis requires one atom per periodic site. Default limits are 0.35 Å maximum displacement and a gap greater than 0.01 Å between the nearest two basis distances. Reference files must retain atom order. SOF and SRO read named POSCARs without removing duplicates. SRO rejects periodic overlaps (≤ 10⁻⁸ Å).
基点法要求每个周期格点恰有一个原子。默认最大位移为 0.35 Å，最近两个基点的距离差须大于 0.01 Å。参考文件须保持原子顺序。SOF 和 SRO 读取带元素名的 POSCAR，不自动去重。SRO 拒绝周期重合（距离 ≤ 10⁻⁸ Å）。

SOF and SRO validate optional velocity blocks without changing positions. `Lattice velocities and vectors` must immediately follow the coordinates, with state 0 or 1 and six numeric triples. Ion velocities start with a blank line, `Cartesian` (C/K/Kpoints) or `Direct` (D), followed by exactly N finite numeric triples. After a blank line, N bare triples are interpreted as velocities. The CLI warns on stderr and records this assumption in JSON `warnings`. Velocity and lattice-vector rows require three finite ASCII decimal numbers, optionally signed and optionally using E/e exponents. Inline annotations after the required atom coordinates and any selective flags are ignored. Standalone trailing comments, annotations on velocity rows and predictor-corrector records are rejected.
SOF 和 SRO 校验可选速度块，速度不参与坐标计算。晶格速度块须紧跟坐标，由 `Lattice velocities and vectors`、状态 0 或 1 和六行三列数值组成。原子速度块以空行、`Cartesian`（C/K/Kpoints）或 `Direct`（D）起始，随后恰有 N 行。空行后恰好 N 行裸三元组与速度无法区分，按速度处理，命令行会在标准错误中提示，并在 JSON 的 `warnings` 中记录。速度块和其中的晶格矢量每行须为三个有限 ASCII 十进制数，允许正负号及 E/e 指数。原子坐标及必需的选择性动力学标志后的行内注释会被忽略。独立尾注、速度行注释和预测校正记录会被拒绝。

The template method maps atoms one-to-one onto the expanded template. Give the origin as a fractional offset of the expanded cell and record the crystallographic choice in `origin_convention`. Distances and tolerances are in angstrom. If an alternate complete mapping fits within `--distance-tolerance` and its mean distance differs from the best mapping by at most `--ambiguity-tolerance`, the report identifies the ambiguous sites. Duplicate coordinates, distance failures, and ambiguous mappings produce a diagnostic report and exit with status 2.
模板法把原子一一映射到展开后的模板位点。原点用扩胞后的分数坐标偏移表示，在 `origin_convention` 中记录晶体学约定。距离和容差单位为 Å。若另一套完整配对也满足距离上限，且与最佳配对的每原子平均距离之差在歧义容差以内，报告会列出候选位点。重复坐标、超距或歧义映射会写入诊断报告并返回状态码 2。

Both methods write `<input>.sof-inference.json` beside the input by default (override with `--out`) and never modify the input file. The report records `method`, `status`, `origin_source`/template, group counts and fractions, and the atom-to-site mapping.
两种方法默认在输入旁写出 `<input>.sof-inference.json`（可用 `--out` 覆盖），且不改写输入文件。报告记录 `method`、`status`、`origin_source` 或模板、分组计数与占位分数，以及原子到位点的映射。

Minimal template and target examples

```json
{
  "schema": "poscarkit.site-template/v1",
  "lattice": [[2, 0, 0], [0, 3, 0], [0, 0, 4]],
  "sites": [
    {"site_id": "A-0", "fractional": [0, 0, 0], "group": "A", "tdb_sublattice": 1},
    {"site_id": "B-0", "fractional": [0.5, 0.5, 0.5], "group": "B", "tdb_sublattice": 2}
  ],
  "factors": [2, 1, 1],
  "origin": [0, 0, 0],
  "origin_convention": "Origin at A-0 in the expanded cell"
}
```

```json
{"A": {"Al": 0.5, "Ti": 0.5}, "B": {"Al": 0.5, "Zr": 0.5}}
```

The expanded lattice is `diag(factors) @ lattice`. Each unit-cell site repeats along those factors. The template's `group` controls site assignment, so an element shared by multiple groups remains distinguishable by geometry. Target differences are reported as inferred fraction minus target fraction. The report also records the template, atom-to-site mapping, distance summary, group counts, and occupancy fractions.
扩胞晶格按 `diag(factors) @ lattice` 计算，模板中的每个位点沿扩胞因子展开。分组由模板 `group` 决定，因此不同组共享同一元素时仍按几何位置区分。目标差定义为“反推占位分数 − 目标占位分数”。报告会保存模板、原子到位点的对应、距离统计、分组计数和占位分数。

### Short-range order · 短程有序

```bash
poscarkit sro --input POSCAR CONTCAR --outdir sro-results --nneigh 0 8 14
poscarkit sro --input CONTCAR --outdir sro-results --nneigh 0 8 14 --template site-template.json
```

`poscarkit sro` is the only supported user entry point. The package backend in `src/modeling/sro.py` computes alpha, pair counts, and shells; `scripts/sro_warren_cowley.py` is a legacy wrapper around the same code and writes the older TXT/CSV/heatmap files. OVITO and `WarrenCowleyParameters` are not required and are not part of the base install; they are declared only in the optional `sro-ovito` extra for external cross-checks.
`poscarkit sro` 是唯一受支持的用户入口。数值逻辑位于 `src/modeling/sro.py`；`scripts/sro_warren_cowley.py` 只是同一代码的 legacy 包装，用于生成旧版 TXT/CSV/热图文件。OVITO 与 `WarrenCowleyParameters` 不是必需依赖，也不在基础安装中，仅在可选 `sro-ovito` extra 中声明，供外部交叉验证使用。

`--nneigh` gives strictly increasing **cumulative directed neighbor counts per center**, beginning with 0. It is not a distance cutoff. The command writes `<input-name>.sro.json` and `<input-name>.sro.csv` for each input under `--outdir`. JSON records the shell boundaries and distances, elemental pair counts, conditional probabilities, bulk concentrations, Warren–Cowley α, and directed periodic-image edges. CSV includes element and optional group pair records plus each directed edge's site indices and image translation.
`--nneigh` 是每个中心的**累计有向邻居数**，必须从 0 开始严格递增；它不是距离截断值。命令为每个输入在 `--outdir` 下写出 `<输入文件名>.sro.json` 和 `<输入文件名>.sro.csv`。JSON 记录壳层边界与距离、元素配对计数、条件概率、全胞元素浓度、Warren–Cowley α 及周期像有向边。CSV 包含元素和可选分组配对，以及带位点索引和周期像位移的逐边记录。

The dimensionless parameter is `αᵢⱼ = 1 − P(j|i)/cⱼ`: rows are center elements, columns are neighbor elements, and `cⱼ` is the whole-cell concentration. `α < 0` means neighbor `j` is enriched relative to that reference; `α > 0` means it is depleted. Undefined values are JSON `null`, never zero. This whole-cell reference is reported separately from the finite-cell S/R references used by the later SQS comparison.
无量纲参数为 `αᵢⱼ = 1 − P(j|i)/cⱼ`：行是中心元素，列是邻居元素，`cⱼ` 为全胞浓度。`α < 0` 表示邻居 `j` 相对该参考富集，`α > 0` 表示贫化；未定义值用 JSON `null` 表示，不填零。这里的全胞参考与后续 SQS 对照中的有限胞 S/R 参考分开报告。

Without `--template`, shells are ranked from the input structure's actual lattice and coordinates. With `--template`, POSCAR atoms are mapped by M1a, their species are projected onto template sites, and every input uses the same ideal expanded-template periodic shell graph. This makes a relaxed CONTCAR comparable to its unrelaxed POSCAR without re-ranking neighbors by relaxed distances. The JSON states the selected shell-geometry source. If a requested boundary splits tied neighbors, or a requested shell contains a periodic image of the same atom, the command writes a diagnostic report and exits with status 2. Choose a complete distance shell; enlarge the supercell or reduce `--nneigh` to avoid self images.
不提供 `--template` 时，按输入结构的实际晶格和坐标排序划壳。提供模板时，先按 M1a 映射 POSCAR 原子并将元素投到模板位点，再对所有输入使用同一套理想扩胞模板周期壳层图。这样弛豫后的 CONTCAR 与弛豫前 POSCAR 可直接比较，不会因实际距离变化而重新排序。JSON 会标明壳层几何来源。若壳层边界切开等距邻居，或请求壳层包含同一原子的周期像，命令会写诊断报告并以状态码 2 退出。请选择完整距离壳层；扩大超胞或减少 `--nneigh` 可避免自像。

### Supercell · 超胞生成

```bash
poscarkit supercell --poscar POSCAR.vasp --factors 2 2 2 --outdir output/
poscarkit supercell --poscar POSCAR.vasp --factors 2 2 2 --by-ase
```

### Compare · 比较

```bash
poscarkit compare --poscar1 POSCAR1.vasp --poscar2 POSCAR2.vasp
```

### Merge · 合并

```bash
poscarkit merge --poscars POSCAR1.vasp POSCAR2.vasp --outdir output/
poscarkit merge --poscars A.vasp B.vasp C.vasp --outdir output/
```

### Separate · 分离

```bash
poscarkit separate --poscar POSCAR.vasp --key note --outdir output/
poscarkit separate --poscar POSCAR.vasp --key symbol --outdir output/
```

### Surface · 表面

```bash
poscarkit surface POSCAR.vasp --miller 1 1 1 --layers 3 --vacuum 15.0 --name my_slab
poscarkit surface POSCAR.vasp --miller 1 1 0 --layers 4 --fix-layers 2 --fix-z-only
```

Outputs N and N+1 layer slabs per termination with Selective Dynamics (F F F or T T F),
vacuum (bottom 2 Å + top), and a summary CSV with composition deviation, dipole moment, etc.
输出每个终止面的 N 和 N+1 层 slab，包含真空层、选择性动力学约束和汇总 CSV。

## Interactive Mode · 交互模式

Launch the interactive numbered menu:

```bash
python -m src.cli.poscarkit_interact
```

```
 1) Help                5) Slice to layers    9)  Merge
 2) Read config         6) Slice to CountCN  10) Separate
 3) Run Modeling        7) Make Supercell    11) Import to Model
 4) Count CN            8) Compare           12) Thermo Analysis
                                          13) Surface Slab
```

---

## Configuration · 配置

The `config.toml` file defines phases, sublattice geometries, and SOF parameters.
`config.toml` 文件定义晶体相、亚晶格几何和 SOF 参数。

Key parameters · 关键参数:

| Parameter · 参数 | Description · 描述 |
|---|---|
| `name` | Work name · 工作名称 |
| `poscar` | Input POSCAR path · 输入文件路径 |
| `outdir` | Output directory · 输出目录 |
| `phase` | Crystal structure: `fcc`, `bcc`, `hcp` · 晶体结构类型 |
| `supercell_factors` | Expansion factors e.g. `[3, 3, 3]` · 超胞因子 |
| `shuffle_seeds` | Random seeds for reproducibility · 随机种子 |
| `batch_size` | Number of parallel modeling batches · 并行批次数 |
| `enable_sqs` | Enable SQS generation · 启用 SQS 生成 |
| `cutoff_mult` | CN cutoff multiplier · 配位截断倍数 |
| `by_ase` | Use ASE for CN / supercell · 使用 ASE 后端 |
| `pbc` | Periodic boundary conditions for CN · 配位统计周期边界 |

SOFs are defined per phase per sublattice · SOFs 按相/亚晶格定义:

```toml
[fcc.1a.sofs]
V = 1.0

[fcc.3c.sofs]
Co = 0.4444
Ni = 0.4444
V = 0.1112
```

Custom phases can be added · 可添加自定义相 (see `config.toml` Advanced Usage).

---

## Project Structure · 项目结构

```
.
├── examples/                    # sample POSCARs · 示例文件
├── old/                         # legacy scripts · 旧版脚本
├── src/
│   ├── cli/                     # command-line interface · 命令行接口
│   │   ├── poscarkit.py         #    CLI entry · 命令行入口
│   │   └── poscarkit_interact.py#    interactive menu · 交互菜单
│   ├── config/                  # metadata & default config · 元数据与默认配置
│   ├── io/                      # SOF data import · SOF 数据导入
│   │   ├── ir.py                #    intermediate representation · 中间表示
│   │   └── readers/             #    format-specific readers · 格式读取器
│   ├── modeling/                # core modeling · 核心建模
│   │   ├── base.py              #    Atom, Struct, SimplePoscar
│   │   ├── countcn.py           #    CN counter with KDTree & ASE backends
│   │   ├── model.py             #    ModelStruct — shuffle & SQS allocation
│   │   ├── site_geometry.py     #    SiteTemplate for explicit site/group maps
│   │   ├── sof_basis.py         #    NumPy FCC 1a/3c basis method
│   │   ├── sof_infer.py         #    template-method atom-to-site matching
│   │   ├── sro.py               #    Warren-Cowley alpha and pair statistics
│   │   ├── slice.py             #    Slicer — Miller-index layer slicing
│   │   ├── surface.py           #    SurfaceBuilder — slab generation · 表面 slab 建模
│   │   └── supercell.py         #    supercell generation · 超胞生成
│   ├── thermo/                  # thermodynamics · 热力学计算
│   │   ├── tdb.py               #    TDB parser · TDB 解析器
│   │   ├── sconf.py             #    configurational entropy · 构型熵
│   │   ├── deltaG.py            #    Gibbs free energy · Gibbs 自由能
│   │   └── plot.py              #    thermo plots · 热力学绘图
│   ├── utils/                   # utilities · 工具
│   └── workflow/                # high-level workflows · 高层工作流
│       ├── import_to_model.py   #    import SOFs from CSV/XLSX and run modeling
│       ├── modeling.py          #    supercell + allocation · 超胞+分配
│       ├── slice_to_countcn.py  #    slice + CN per layer · 切片+逐层配位
│       └── thermo.py            #    Sconf + DeltaG pipeline · 热力学管道
├── tests/                       # unit tests · 单元测试
├── scripts/                     # development-only scripts (not packaged) · 仅开发脚本（不打包）
├── main.py                      # program entry · 程序入口
├── pyproject.toml               # project metadata & deps · 项目元数据
├── config.toml                  # user configuration · 用户配置
└── README.md
```

---

## Testing · 测试

```bash
python -m pip install -e ".[dev]"
python -m pytest -ra --tb=short                 # authoritative full suite · 全量测试唯一口径
python -m pytest tests/modeling/test_supercell.py -q
```

Run pytest from the repository root so `tests/io` does not shadow the standard-library `io` module. `python -m unittest discover -s tests -t .` is a fallback but cannot collect pytest parametrization. The structure tests use pymatgen to read back POSCAR files. Tk GUI tests require a working display or Xvfb and are skipped per class with an explicit reason when Tk is unavailable.
请在仓库根目录运行 pytest，避免 `tests/io` 遮蔽标准库 `io`。`python -m unittest discover -s tests -t .` 仅作备用，无法收集 pytest 参数化用例。结构测试通过 pymatgen 回读 POSCAR；Tk 图形界面测试需要显示环境或 Xvfb，Tk 不可用时按测试类跳过并给出明确原因。

---

## Build · 编译

Packaged with Nuitka · 用 Nuitka 打包:

```bash
pip install nuitka
nuitka --standalone --onefile --output-dir=dist --jobs=4 --lto=yes \
    --follow-imports --enable-plugins=tk-inter --include-package=pandas  \
    --nofollow-import-to=matplotlib.tests --nofollow-import-to=pandas.tests \
    --nofollow-import-to=pytest --nofollow-import-to=setuptools.tests \
    --windows-icon-from-ico="src/gui/poscarkit.ico" --windows-console-mode=disable \
    main.py
```

---

## License · 许可证

MIT © 2025 MCMF, Fuzhou University · MCMF
