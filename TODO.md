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

- [ ] **P1-1 统一 SRO 用户入口**
  文件：`src/modeling/sro.py`、`src/cli/poscarkit.py`、`scripts/sro_warren_cowley.py`、`tests/modeling/test_sro_cli.py`、`pyproject.toml`。
  验收：`poscarkit sro` 为唯一入口；脚本改为薄封装或明确标注 legacy；OVITO/`WarrenCowleyParameters` 只作可选 extra，不进入基础依赖；`poscarkit sro --help` 列出 `--nneigh`、模板和输出参数；`tests/modeling/test_sro_cli.py` 全过，`src` 运行时不导入 `scripts`。

- [ ] **P1-2 核对 SRO 近邻壳层与数值**
  文件：`src/modeling/sro.py`、`scripts/sro_warren_cowley.py`、`tests/modeling/test_sro_cli.py`。
  验收：同一理想 FCC 结构两后端的累计壳层为 12/18/42/54，B2 用 `0/8/14` 手算；壳层距离、pair count、alpha 在确定性 fixture 上差 ≤1e-6（若不能达到则记录明确容差和原因）；JSON/CSV 字段一致；无 OVITO 时可选测试 skip 且原因明确。

- [ ] **P1-3 统一两种 SOF 算法的用户接口并保留区别**
  文件：`scripts/sublattice_sof.py`、`src/modeling/sof_infer.py`、`src/cli/poscarkit.py`、`docs/sublattice-sof-numpy-method.md`、`README.md`。
  验收：目标接口为 `poscarkit sof-infer --method basis|template`（或 P0-1 记录的接口方案）；basis 必须提供 `origin`/`reference_poscar` 才输出绝对 1a/3c，template 必须提供显式 `origin` 并按 site/group 映射；两种算法不互相静默回退；文档用表格列出输入、输出、适用场景；`poscarkit sof-infer --help` 与实际参数一致。

- [ ] **P1-4 补 SOF 平移与异常输入测试**
  文件：`tests/test_sublattice_sof.py`、`tests/modeling/test_sof_infer.py`。
  验收：对同一 FCC 超胞施加 ±0.125/0.25/0.375 分数平移，显式 origin/reference 结果逐原子一致；模板法在原子重排、PBC 包裹、≤0.1 Å 弛豫后映射一致；缺 origin、原子数不符、重复坐标、歧义映射、非立方超胞均非零退出并给出可操作 stderr；输入文件字节不变。

- [ ] **P1-5 整理 scripts 打包归属**
  文件：`pyproject.toml`、`scripts/*.py`、`README.md`、`MANIFEST.in`（如需）。
  验收：先列出每个脚本的用途和是否运行时依赖；明确 dev-only 或 package；若 dev-only，wheel/sdist 不含 `scripts` 且 README 写明；若打包，补 package/entry point 和安装后测试；`python -m build` 成功，干净 venv 安装 wheel 后 `poscarkit --help` 正常，`src` 运行时不依赖 `scripts`。

- [ ] **P1-6 去掉 analyze_001_occupancy.py 硬编码路径**
  文件：`scripts/analyze_001_occupancy.py`。
  验收：删除个人 Tencent Files 绝对路径默认值；`--poscar`/`--transformed`/`--outdir` 为显式参数（或仓库相对默认）；无参数时打印用法并非零退出；临时 fixture 运行只写 `--outdir`；`rg "Tencent Files|D:/" scripts` 无命中。

- [ ] **P1-7 未跟踪文件筛选与归属**
  文件：`AGENTS.md`、`docs/fcc-001-occupancy-reconstruction-report.md`、`docs/lammps-mcmd-sof-constraint.md`、`docs/sublattice-sof-numpy-method.md`、`scripts/`、`tests/test_sublattice_sof.py`、`.gitignore`。
  验收：逐项标记 keep/commit/ignore/delete 及理由；生成物、缓存、临时目录不进入待提交；`git status --short` 只剩本 TODO 和已复核文件；不改 stash、分支或远端。

- [ ] **P1-8 更新文档与 CLI 计数**
  文件：`README.md`、`AGENTS.md`、`docs/POSCARKIT用户说明书.md`、`docs/POSCARKIT设计说明书.md`、`src/cli/poscarkit_interact.py`、`src/gui/app.py`。
  验收：文档子命令数与 `poscarkit --help` 一致（当前实际 14 个）；交互菜单和 GUI 按钮数一致；`rg "12 subcommands|13 options"` 无过期表述；新增 `sof-infer`、`sro` 的输入输出和限制有说明。

- [ ] **P1-9 安装包与 CLI 冒烟**
  文件：`pyproject.toml`、`main.py`、`src/cli/poscarkit.py`、`.github/workflows/release.yml`。
  验收：`python -m build` 产出 wheel/sdist；干净 venv `pip install dist/*.whl`；`poscarkit --version` 与 `pyproject.toml` 一致；`help`、`modeling --help`、`sof-infer --help`、`sro --help`、`import-to-model --output print` fixture 均返回 0；无缺 `tomlkit`/ASE/matplotlib；Tk 不可用时 GUI 导入有明确 skip。

- [ ] **P1-10 代码审查（发布前建议）**
  文件：`git diff main...feat-sublattice-sof`、工作区 diff、`stash@{0}` 只读 diff；`src/`、`scripts/`、`tests/`。
  验收：审查记录覆盖绝对路径、密钥、调试输出、输入覆盖、异常退出码、静默回退和重复实现；高风险项已处理，或记录明确理由和后续安排；审查后更新 P0/P1 清单状态。

- [ ] **P1-11 版本与 CI 检查（发布前建议）**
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
