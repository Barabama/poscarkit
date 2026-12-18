# poscarkit 重构与发布建议 TODO

> 编写日期：2026-12-15。范围：仅本地清单；未改 stash、分支或远端。
> 建议优先级：P0 建议先处理 SOF 接口与测试基线；P1 建议随后处理发布相关重构与检查；P2 可在发布后清理。分级仅表示建议顺序和技术依赖，不阻止并行开展其他工作。
> 技术依赖：建议先解决 SOF 接口（P0-1/P0-2）与测试基线（P0-3/P0-4），再扩展 SOF/SRO 相关功能（P1-1 至 P1-4）。
> 本文件为新建；仓库内未发现同用途 TODO/清单，既有 `docs/superpowers/plans/` 计划未改动。

## 只读核对基线（不是已完成项）

- `feat-sublattice-sof`（a3215c8）的 `scripts/sublattice_sof.py` 为 148 行，仅自动检测原点；`stash@{0}` 版本为 387 行，新增 `origin`/`basis_offset`/`reference_poscar`/`require_origin` 及对应 CLI 参数；工作区仍是 169 行的旧接口。工作区 `tests/test_sublattice_sof.py` 与 stash 未跟踪版本 SHA256 相同，但工作区脚本仍是旧接口，导致 6 项测试中 5 项 `TypeError`、1 项警告断言失败。
- 本次只读运行：`python -m pytest --collect-only -q` 收集 240 项；`python -m pytest tests -q` 为 229 passed、11 failed（3 个 GUI、6 个 SOF、2 个 import-to-model；其中 5 个与当前环境缺少 `tomlkit` 有关）。`python -m unittest discover tests` 只收集 81 项。以上是本次运行结果，不是历史统计，也不代表修复后状态。
  > 以上为 P0 处理前的基线快照。处理后的实测结果见下方“P0 完成记录”。
- 当前 shell 的 `poscarkit` 命令不可用；`pip show poscarkit` 的 editable 安装指向另一份 SOFsTools/poscarkit 工作副本，与当前仓库不一致。隔离环境需重新安装后验证，不能复用该全局环境。

## 建议顺序与技术依赖

P0-1 → P0-2 → P0-3/P0-4 → P0-5 → P1-1 → P1-2 → P1-3 → P1-4 → P1-5/P1-6/P1-7 → P1-8/P1-9 → P1-10 → P1-11 → P2。

建议先由 P0-1/P0-2 固定 SOF 接口，再由 P0-3/P0-4 固定测试环境与收集口径；随后再处理 P1-1 至 P1-4 的 SRO/SOF 扩展。打包、文档和发布检查依赖对应实现完成。

## P0 建议优先处理（SOF 接口与测试基线）

### P0 完成记录（2026-12-15，本地工作区实测）

隔离环境：仓库内 `.venv`（`python -m venv`，Python 3.12.11）；
`pip install -e ".[dev]"` 后 numpy 2.3.5 / pandas 2.3.3 / ase 3.26.0 / pymatgen 2026.10.24 /
matplotlib 3.10.8 / tomlkit 0.15.3 / pytest 9.2.0；`pip check` 输出 `No broken requirements found.`
未使用、未修改系统或用户 Python；未切换分支、未 stash/apply/pop、未暂存/提交/推送。

- [x] **P0-1 只读比对 SOF 三版并记录接口决策**
  验收依据：三版只读比对如下，`git stash list` 未变（6 条），`git status` 仅新增本文件与已存在未跟踪项。
  | 版本 | 行数 | 接口 | 绝对 1a/3c 语义 |
  |---|---|---|---|
  | `feat-sublattice-sof`（a3215c8） | 148 | `assign_sublattice(frac, lat, shape, basis, radius)` + `main()` 读 `sys.argv[1]` | 无：仅自动检测原点，任意平移后仍把首个簇当角位，静默给出“绝对”标签 |
  | `stash@{0}`（4981760，`stash@{0}^3` 未跟踪树） | 436（原 387 行版本 + 本次错误处理） | 追加 `origin`/`basis_offset`/`reference_poscar`/`origin_tolerance`/`reference_tolerance`/`require_origin`；CLI `--origin/--basis-offset/--reference-poscar/--require-origin/--allow-ambiguous-labels` | 有：显式 origin/reference 才校验并输出绝对 1a/3c；缺省告警并只给相对 cluster 标签 |
  | 工作区旧接口（本次修改前） | 169 | 仅 `assign_sublattice(frac, lat, shape, basis, radius)` | 无：静默假定惯例原点 |
  决策：唯一接口采用 stash 语义（显式 `origin`/`reference_poscar` 才产生绝对标签，`require_origin` 拒绝无来源调用，缺省 `UserWarning` + 相对 cluster 输出），并保留旧位置参数 `basis`/`radius` 与旧默认调用行为；`basis_offset` 作为 `origin` 别名。`tests/test_sublattice_sof.py` 与 `stash@{0}^3` 版本 SHA256 相同（4865C087…），按该接口对齐。文档 `docs/sublattice-sof-numpy-method.md` 的“origin-agnostic/自动原点即绝对标签”表述已同步修正为“需显式来源”，并补充错误语义与参考文件须同原子顺序的说明。

- [x] **P0-2 按 P0-1 对齐脚本与测试**
  验收依据：`.\.venv\Scripts\python -m unittest tests.test_sublattice_sof` → `Ran 8 tests ... OK`
  （原 6 项全部保留，新增坏文件、输入不变 2 项）。
  显式 `origin=[0.125,0.25,0.375]` 与 `reference_poscar` 对同一平移超胞均得到逐原子一致 1a/3c；
  `require_origin=True` 无来源时 `ValueError(... require_origin ...)`；缺省无来源触发 `UserWarning`
  （含 “absolute FCC 1a/3c labels”）；参考文件原子数不符 → `ValueError("... same number of atoms ...")`；
  坏文件 → `ValueError("... malformed POSCAR ...")`，CLI 退出码 2 且 stderr 无 traceback；输入 POSCAR 前后 SHA256 一致。
  关键改动：`scripts/sublattice_sof.py` 的 `read_poscar` 增加结构校验与可读错误、`main()` 捕获
  `OSError/ValueError/RuntimeError` 返回 2；`tests/test_sublattice_sof.py` 新增坏文件与输入不变测试。

- [x] **P0-3 隔离环境核实 tomlkit 与依赖**
  验收依据：新建 `.venv` 后 `python -c "import tomlkit"` 成功（0.15.3），`pip check` 无 broken；
  原 5 个 tomlkit 相关失败（3 GUI + 2 import-to-model）在隔离环境消失，`tests/gui` 54 passed、
  `tests/workflow/test_import_to_model.py` 9 passed。根因是系统 miniconda 环境缺 `tomlkit`，不是代码缺陷；
  `tomlkit>=0.13.3` 已在 `[project].dependencies` 中声明，无需改依赖。

- [x] **P0-4 统一完整测试收集口径**
  验收依据：`python -m pytest --collect-only -q` 196 项（精简前 240）；`python -m unittest discover
  -s tests -t .` 收集 158 项（精简前 81，修复发现口径后一度 204），无 import-time skip。
  差额 38 项全部来自 pytest `parametrize`（CLI/SQS/SRO/thermo/import-to-model 的参数化），unittest
  无法表达，已按验收允许的第二种方式在 `AGENTS.md` 明确 `python -m pytest` 为唯一全量口径，CI 已使用
  同一 runner。
  关键改动：`tests/{,cli,gui,io,utils,workflow}/__init__.py` 使各目录可发现（原缺 `__init__.py`
  导致 unittest 只收 81 项）；`tests/gui/test_gui.py` 把模块级 `raise unittest.SkipTest` 改为
  按类 `skipUnless`，Tk 缺失时 pytest 仍收集、原因可见；`pyproject.toml` 增 `testpaths=["tests"]`；
  `AGENTS.md` 更新安装/全量/单模块命令与 `-t .` 说明。
  测试精简（240 → 196，净 -44；合并/删除 47 项重复或只绑定内部实现的断言，新增 3 项行为覆盖）：
  `tests/utils/test_progress.py` 23 → 7（原 23 项几乎逐字重复“输出里出现 desc 标签”，改为迭代语义、
  手动更新/close、wrap 缺参数、选项透传、异常路径等 7 项，行为覆盖保留）；`tests/gui/test_gui.py`
  54 → 35（`_toml_value` 11 项逐类型断言改为 2 项 TOML round-trip；`_parse_temps` 8 → 3、`_parse_seeds`
  7 → 2 改为分隔符参数化子测试）；`tests/cli/test_cli.py` 33 → 21（4 个 compare/merge/separate/slice 的
  “坏路径→1” 合并为 1 个 9 场景子测试并新增 stderr 断言；supercell 两个后端、countcn 三种后端、
  modeling 单/多 seed、main 两条分派路径各合并；新增 `cmd_help` 与 `main()` 两条 GBK 控制台回归）；
  `tests/test_sublattice_sof.py` 6 → 8（新增坏文件、输入不变）。未删除任何数值正确性、I/O、
  兼容性或错误提示覆盖，未放宽断言、未 skip、未屏蔽失败。

- [x] **P0-5 复现并修复 CLI 偶发问题**
  验收依据（隔离环境，cwd=仓库根，code page 936）：`poscarkit --version` 退出 0；`poscarkit help`
  连续 20 次退出码全 0（修复前 20/20 退出 1）；`python main.py help` 退出 0；`poscarkit thermo
  --data <missing> --tdb <missing>` 连续 20 次均为退出 1、同一 `Data file not found: ...` 类别、
  无 traceback；`import-to-model --output print` 的 stdout 可被 `json.loads`（`test_cmd_import_to_model_print` 通过）。
  根因：`cmd_help` 打印 `©`（`src/config/__init__.py` 的 `VERSION`）在 GBK 控制台触发
  `UnicodeEncodeError`，被 `main()` 兜底捕获后返回 1 并打印 traceback，表现为“偶发”失败（取决于终端编码）。
  关键改动：`src/cli/poscarkit.py` 新增 `_print_safe()`，不可编码字符按终端编码替换输出，`cmd_help` 改用它；
  `tests/cli/test_cli.py` 增加 GBK 控制台回归测试，并把 9 个重复的“坏路径 → 1”用例合并为参数化子测试。
  未复用指向 `SOFsTools/poscarkit` 的全局 editable 安装。

## P1 建议在发布前处理（重构与检查）

- [x] **P1-1 统一 SRO 用户入口**
  文件：`src/modeling/sro.py`、`src/cli/poscarkit.py`、`scripts/sro_warren_cowley.py`、`tests/modeling/test_sro_cli.py`、`pyproject.toml`。
  验收：`poscarkit sro` 为唯一入口；脚本改为薄封装或明确标注 legacy；OVITO/`WarrenCowleyParameters` 只作可选 extra，不进入基础依赖；`poscarkit sro --help` 列出 `--nneigh`、模板和输出参数；`tests/modeling/test_sro_cli.py` 全过，`src` 运行时不导入 `scripts`。
  完成记录：`scripts/sro_warren_cowley.py` 已改为调用 `src.modeling.sro.calculate_sro` 的 legacy 薄封装，旧位置参数与 TXT/CSV/热图输出保留；`pyproject.toml` 仅新增可选 extra `sro-ovito`（`ovito`/`WarrenCowleyParameters`），基础与 dev 依赖不含它们，脚本本身也不导入它们。`poscarkit sro --help` 列出 `--input/--outdir/--nneigh/--template` 及容差参数；`rg "from scripts|import scripts|scripts\." src` 无命中；`tests/modeling/test_sro_cli.py` 11 passed + 1 optional skip。

- [x] **P1-2 核对 SRO 近邻壳层与数值**
  文件：`src/modeling/sro.py`、`scripts/sro_warren_cowley.py`、`tests/modeling/test_sro_cli.py`。
  验收：同一理想 FCC 结构两后端的累计壳层为 12/18/42/54，B2 用 `0/8/14` 手算；壳层距离、pair count、alpha 在确定性 fixture 上差 ≤1e-6（若不能达到则记录明确容差和原因）；JSON/CSV 字段一致；无 OVITO 时可选测试 skip 且原因明确。
  完成记录：新增理想 FCC 2×2×2 测试，累计壳层 12/6/24/12（累计边界 12/18/42/54），距离 2.5456/3.6/4.4091/5.0912 Å，第一壳层 pair count 32×12，Al–Ti α=−1/3 与手算一致；新增 B2 `0/8/14` 手算断言（8 个异类近邻、6 个同类次近邻，α=±1）；legacy 脚本 CSV 与 `poscarkit sro` JSON 逐记录对比，α 差 ≤1e-8（脚本保留 6/8 位小数格式，数值来源同一后端）。可选 OVITO 交叉验证测试在未安装时以明确原因 skip（本次 1 skipped），不影响包内后端。

- [x] **P1-3 统一两种 SOF 算法的用户接口并保留区别**
  文件：`scripts/sublattice_sof.py`、`src/modeling/sof_infer.py`、`src/cli/poscarkit.py`、`docs/sublattice-sof-numpy-method.md`、`README.md`。
  验收：目标接口为 `poscarkit sof-infer --method basis|template`（或 P0-1 记录的接口方案）；basis 必须提供 `origin`/`reference_poscar` 才输出绝对 1a/3c，template 必须提供显式 `origin` 并按 site/group 映射；两种算法不互相静默回退；文档用表格列出输入、输出、适用场景；`poscarkit sof-infer --help` 与实际参数一致。
  完成记录：basis 核心移入 `src/modeling/sof_basis.py`（`assign_sublattice`、`infer_basis_report`、`read_poscar`、`supercell_shape`），`scripts/sublattice_sof.py` 变为保留旧位置参数的薄封装；`poscarkit sof-infer --method basis|template` 显式分派，`--method` 缺省时有 `--template` 走 template，否则 basis。basis 仅在显式 `--origin`/`--basis-offset`/`--reference-poscar` 时输出绝对 1a/3c，否则相对 `cluster_0..3` 并告警，`--require-origin` 拒绝；template 要求带显式 `origin` 的 SiteTemplate 并按 site/group 映射。交叉参数（basis+`--template`/`--target`、template+`--origin` 等）报错退出 1，不互相回退。README 与 `docs/sublattice-sof-numpy-method.md` 均有输入/输出/适用场景对照表；`sof-infer --help` 与参数定义一致。

- [x] **P1-4 补 SOF 平移与异常输入测试**
  文件：`tests/test_sublattice_sof.py`、`tests/modeling/test_sof_infer.py`。
  验收：对同一 FCC 超胞施加 ±0.125/0.25/0.375 分数平移，显式 origin/reference 结果逐原子一致；模板法在原子重排、PBC 包裹、≤0.1 Å 弛豫后映射一致；缺 origin、原子数不符、重复坐标、歧义映射、非立方超胞均非零退出并给出可操作 stderr；输入文件字节不变。
  完成记录：`tests/modeling/test_sof_infer.py` 14 passed，新增显式 origin 平移+重排后按元素逐原子组别一致、reference_poscar 绝对标签、无来源相对簇+告警、`--require-origin` 拒绝、非立方胞提示改用 `--method template`、方法交叉参数拒绝、`sof-infer --help` 覆盖；模板法原有测试已覆盖原子重排、PBC 包裹、≤0.1 Å 弛豫、重复坐标、歧义映射、缺 origin、VASP4 无元素名与不覆盖输入。`tests/test_sublattice_sof.py` 8 passed（坏文件、输入不变保留）。说明：现有平移测试为 +0.125/+0.25/+0.375 方向，参考脚本测试覆盖 origin/reference 同一平移；未额外枚举 8 个符号组合。

- [x] **P1-5 整理 scripts 打包归属**
  文件：`pyproject.toml`、`scripts/*.py`、`README.md`、`MANIFEST.in`（如需）。
  验收：先列出每个脚本的用途和是否运行时依赖；明确 dev-only 或 package；若 dev-only，wheel/sdist 不含 `scripts` 且 README 写明；若打包，补 package/entry point 和安装后测试；`python -m build` 成功，干净 venv 安装 wheel 后 `poscarkit --help` 正常，`src` 运行时不依赖 `scripts`。
  完成记录：新增 `scripts/README.md` 列出 4 个脚本的用途与“均非运行时依赖”；`scripts/` 定为 dev-only，`MANIFEST.in` 裁剪 `scripts` 与 `tests`，wheel/sdist 经检查均不含 `scripts`（sdist 也不含 `tests`）；README 已写明。`python -m build --wheel --sdist` 成功；干净 venv 安装 wheel 后 `poscarkit --version`（v0.10.8）、`poscarkit sof-infer --help`、`poscarkit sro --help`、仓库外 SOF/SRO 实跑均退出 0；`src` 无导入 `scripts`。

- [x] **P1-6 去掉 analyze_001_occupancy.py 硬编码路径**
  文件：`scripts/analyze_001_occupancy.py`。
  验收：删除个人 Tencent Files 绝对路径默认值；`--poscar`/`--transformed`/`--outdir` 为显式参数（或仓库相对默认）；无参数时打印用法并非零退出；临时 fixture 运行只写 `--outdir`；`rg "Tencent Files|D:/" scripts` 无命中。
  完成记录：删除 `BASE`/`ORIGINAL`/`TRANSFORMED`/`OUTDIR` 个人绝对路径与全局变量，`--poscar`/`--transformed`/`--outdir` 均为 `required=True`；无参数时 argparse 打印用法并退出 2；`rg "Tencent Files|D:/" scripts` 无命中（退出 1）。

- [x] **P1-7 未跟踪文件筛选与归属**
  文件：`AGENTS.md`、`docs/fcc-001-occupancy-reconstruction-report.md`、`docs/lammps-mcmd-sof-constraint.md`、`docs/sublattice-sof-numpy-method.md`、`scripts/`、`tests/test_sublattice_sof.py`、`.gitignore`。
  验收：逐项标记 keep/commit/ignore/delete 及理由；生成物、缓存、临时目录不进入待提交；`git status --short` 只剩本 TODO 和已复核文件；不改 stash、分支或远端。
  完成记录：归属决定：`docs/sublattice-sof-numpy-method.md`、`scripts/sublattice_sof.py`、`tests/test_sublattice_sof.py`、`AGENTS.md`、`TODO.md` 已随 P0 提交；`src/modeling/sof_basis.py`、`scripts/README.md`、`MANIFEST.in`、`.gitignore` 更新为 P1 本地改动。`scripts/analyze_001_occupancy.py`、`scripts/sro_warren_cowley.py`、`scripts/sublattice_poc.py` 为本地未跟踪 dev-only 脚本（P1 重构后仍保留在工作区，不纳入提交）。`docs/fcc-001-occupancy-reconstruction-report.md` 与 `docs/lammps-mcmd-sof-constraint.md` 含个人/服务器路径或内部笔记，keep-local、不提交。`.build-check*/`、`*.whl`、`*.tar.gz` 已加入 `.gitignore`；未动 stash、既有分支或远端。

- [x] **P1-8 更新文档与 CLI 计数**
  文件：`README.md`、`AGENTS.md`、`docs/POSCARKIT用户说明书.md`、`docs/POSCARKIT设计说明书.md`、`src/cli/poscarkit_interact.py`、`src/gui/app.py`。
  验收：文档子命令数与 `poscarkit --help` 一致（当前实际 14 个）；交互菜单和 GUI 按钮数一致；`rg "12 subcommands|13 options"` 无过期表述；新增 `sof-infer`、`sro` 的输入输出和限制有说明。
  完成记录：`poscarkit --help` 与 `add_parser` 均为 14 个子命令；GUI 侧边栏 13 个按钮、表单 12 个、交互菜单 13 个选项已核对一致；README/AGENTS/用户说明书/设计说明书已更新为 14 子命令，并补充 `sof-infer` 两法与 `sro` 的输入输出及限制；`rg "12 subcommands|13 options"` 无命中（退出 1）。`poscarkit_interact.py` 与 `app.py` 计数本就为 13，无需改代码。

- [x] **P1-9 安装包与 CLI 冒烟**
  文件：`pyproject.toml`、`main.py`、`src/cli/poscarkit.py`、`.github/workflows/release.yml`。
  验收：`python -m build` 产出 wheel/sdist；干净 venv `pip install dist/*.whl`；`poscarkit --version` 与 `pyproject.toml` 一致；`help`、`modeling --help`、`sof-infer --help`、`sro --help`、`import-to-model --output print` fixture 均返回 0；无缺 `tomlkit`/ASE/matplotlib；Tk 不可用时 GUI 导入有明确 skip。
  完成记录：`python -m build --wheel --sdist` 成功产出 `poscarkit-0.10.8-py3-none-any.whl` 与 `poscarkit-0.10.8.tar.gz`；仓库外干净 venv 安装 wheel 后 `pip check` 为 `No broken requirements found.`，`poscarkit --version` → `poscarkit v0.10.8`（与 pyproject 一致）；`poscarkit --help`、`modeling --help`、`sof-infer --help`、`sro --help` 均退出 0；仓库外以 FCC fixture 实跑 `sof-infer --origin 0 0 0` 与 `sro --nneigh 0 12 18` 均退出 0 并生成预期文件；`import-to-model --csv sof.csv --config config.toml --phase fcc --factors 2 2 2 --seeds 7 -t 1000 -o print` 在干净 venv 中退出 0 并输出 JSON。Tk 不可用时的类级 skip 在 `tests/gui/test_gui.py` 已有明确原因。未改 `release.yml`（本地无 CI 变更需求）。

- [x] **P1-10 代码审查（发布前建议）**
  完成记录（2026-12-19）：审查覆盖 `git diff main`（40 modified，+2288/-693）与未跟踪候选文件，详见 `docs/release-acceptance-v0.11.0.md` 第 4 节。绝对路径/密钥：`src/`、`scripts/`、`tests/` 无个人路径与密钥（仅保留既有维护者联系方式）；调试输出：CLI 不再打印 traceback；输入覆盖：POSCAR/SOF-SQS-v2/modeling 目录/countcn/SRO/thermo/import-to-model/sof-infer 均拒绝覆盖；退出码：0 成功、1 处理异常、2 诊断 status!=ok、130 中断；静默回退：sof-infer 方法显式、origin 缺失给相对簇+告警或 `--require-origin` 拒绝、温度默认精确匹配、TDB 分段温度范围显式拒绝、POSCAR 不再静默去重、v1 拒绝 `--seeds`；重复实现：`scripts/` 定位 dev-only 并由 `MANIFEST.in` 排除、`check_distributions.py` 校验。已修复高风险项：`import-to-model` provenance 行号 off-by-one（`source_row == source_data_row` 为 1-based 数据行，`source_row_index` 0-based，`source_file_line` 为 CSV 物理行、XLSX 为 `null`），`thermo` CSV `source_row` 对齐，测试与 README 同步；针对 import-to-model 定向测试 3 passed、sof-infer 测试 16 passed，其余见 P1-11 全量结果。次要项已记录理由（manifest `elapsed_s` 非确定、legacy modeling readback 单元素键假设、countcn Linux/Windows 原子重命名）。
  文件：`git diff main...feat-sublattice-sof`、工作区 diff、`stash@{0}` 只读 diff；`src/`、`scripts/`、`tests/`。
  验收：审查记录覆盖绝对路径、密钥、调试输出、输入覆盖、异常退出码、静默回退和重复实现；高风险项已处理，或记录明确理由和后续安排；审查后更新 P0/P1 清单状态。

- [x] **P1-11 版本与 CI 检查（发布前建议）**
  完成记录（2026-12-19）：版本号更新为 `0.11.0`（`pyproject.toml`、README badge、`CHANGELOG.md`、wheel/sdist METADATA、干净 venv `poscarkit --version` 均为 `v0.11.0`；本地 annotated tag `v0.11.0`，未 push/PyPI）。新增锁文件 `requirements.lock.txt`（48 runtime pins）与 `requirements-dev.lock.txt`（56 pins，Python 3.12.11 win64）。本次新跑结果：`python -m build` + `scripts/check_distributions.py` OK（wheel 147198 B sha256 3e473602…，sdist 143318 B sha256 bde4f1b5…）；干净 venv 安装 wheel/sdist 后 `pip check` 0（No broken requirements found）、`--version` v0.11.0；仓库外复制 tests 对 wheel 安装运行 `pytest tests -ra --tb=short -q`：249 passed, 1 skipped（OVITO 可选）, 3 warnings, 30 subtests, 274.43 s（editable 参考运行 249 passed/1 skipped, 251.89 s）；CLI 冒烟（sof-infer basis/template、sro、modeling `--enable-sqs`、import-to-model）退出 0；128-atom Nb–Ti SOF-SQS-v2 replay（seed 20261219, factors 2 4 4, iterations 20000）两次独立运行 POSCAR sha256 9d48ba7a…、template 0761650e… 一致，manifest 仅 `elapsed_s` 不同（去除后 canonical sha256 8edf3a42…），整数化计数 1a Nb24/Ti8、3c Nb36/Ti60，readback 一致。详细证据见 `docs/release-acceptance-v0.11.0.md`。**尚未完成（CI/外部阻塞，需诚实保留）**：GitHub Actions Python 3.11/3.12 × Ubuntu/Windows 矩阵未在本地运行（本地无 remote，未 push）；Nuitka Windows/Linux 可执行文件未本地构建与冒烟；Python 3.11 未本地实测；Linux/macOS 锁文件可能需重解析；未获授权前不做 969 点四元生产/TDB 修改。
  文件：`pyproject.toml`、`.github/workflows/release.yml`、`README.md`。
  验收：版本号和 changelog 更新；CI 在 Python 3.11/3.12 × Ubuntu/Windows 全绿；wheel 和 Windows/Linux 可执行文件冒烟；tag 前建议确认 P0/P1 中的高风险项已处理或已记录理由；发布说明使用本次新跑的测试结果，不引用历史统计。

## P2 可延后清理

- [ ] **P2-1 补 `.conda` 忽略规则**
  文件：`.gitignore`。
  验收：加入 `.conda/`；`git check-ignore -v .conda/python.exe` 命中；`git ls-files .conda` 为空；文档中的 `.conda/python.exe` 改为 `.venv` 或通用 `python`。

- [ ] **P2-2 清理重复/一次性脚本**
  文件：`scripts/sublattice_poc.py`、`scripts/sro_warren_cowley.py`、`scripts/README.md`（如需）。
  验收：P1-1/P1-3 处理后，删除或标注 legacy 的重复实现；README 说明保留原因；无 `src` 运行时导入；`rg` 不再出现两套同名算法入口。

- [ ] **P2-3 清理本地生成物与缓存**
  文件：`.gitignore`、`dist/`、`poscarkit.egg-info/`、`.pytest_cache/`、`logs/`、`output/`、`temp_*`。
  验收：`git status --ignored` 只显示预期忽略项；无构建产物、日志或临时 POSCAR 被跟踪；必要时补 `logs/`、`output/` 规则。

- [ ] **P2-4 标注历史测试统计**
  文件：`docs/superpowers/plans/2026-11-23-calphad-sof-sqs.md`、其他含测试数字的 docs。
  验收：旧数字标注日期/commit/“历史记录，非当前结果”；发布检查只引用本次隔离环境运行结果；不删除历史记录。
