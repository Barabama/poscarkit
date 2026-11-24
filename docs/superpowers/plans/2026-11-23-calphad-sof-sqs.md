# POSCARKIT 功能扩展计划：从 TDB 相平衡到可回验的 SOF-SQS

**[第二章 / POSCARKIT 工具链 · L6 / IF 探索]** M0 测试整改、M1a SOF 反推、M1b Warren–Cowley 短程有序和 M2 SOF-SQS-v2 均已通过主管验收。M3–M4 的实施内容见下文。

## 1. 做什么，以及先做什么

把 Al–Ti–Zr 先导里的建模和回验做成 POSCARKIT 的正式接口：**按位点建模、从结构反推占位并分析近邻、从 TDB 取局部相状态**。温度扫描和成分筛选复用同一批接口，不另建一个通用 CALPHAD 平台。

L4 四个非 Cr 缺项已提交。**POSCARKIT 的第一项开发工作是 M0 测试整改，独立主管验收已通过。** 已修正 M0 抓出的斜晶胞扩胞、整数补差和多表温度对应错误，并让公开产物验收接入发版测试。下一项功能施工再进入 SOF 反推、SQS-v2 和 CALPHAD 接口。[§7 测试质量审查与验收](#7-测试质量审查)

七元候选可并行使用现有 pycalphad 和赵艳旧库做条件筛选，依据实际相集、局部 SOF 和整数化结果再确定 `x/y`、母相与超胞。目标截面为 `Al_xCr_y(HfNbTaTiZr)_(1-x-y)`。已从旧库读取 `BCC` 和 `FCC`，目标七元素均在两相的 constituent 中，位点比为 `1:1`、`1:3`，无 `DIS_PART`。[L4 提交清单](../../../../ht-vasp/data/sqs_mixing/tdb-sqs-campaign-20261117/noncr-recovery-20261123/submissions.json) · [赵艳旧库](../../../../sof-ace/ref_tdb/20260627-16s-bcc+fcc-cxy-hmd.TDB) · [毕业路线](../../../../GRADUATELINE.md)

| 归属 | 做什么 | 不做什么 |
|---|---|---|
| `poscarkit` | SOF 整数化、v2 和普通 SQS、SOF 反推与 SRO；调用 pycalphad 的单点/扫描、局部相选择、图表和交接 | 不实现平衡求解器，不拟合或重写 TDB，不提交集群任务 |
| `repro-atat-phaseforge` | IF-v0 复现证据、七元 IF 候选生成、ORCHID/ORB/评估库来源与参数回放 | 不让候选 TDB 覆盖生产库或成为七元计算的先决条件 |
| `em-tdb-v2` / `ht-vasp` | 分别保留生产 TDB 的参考态/拟合/准入，以及 VASP 输入、计算和数据验收 | 不为 POSCARKIT 重复实现一套结构生成器 |

**老包只参考思路。** [`temp/ht-calphad-master.zip`](../../../../temp/ht-calphad-master.zip) 只参考“取样 → 平衡 → 筛选 → 导出”。不复制源码、不使用其中的 TDB，不移植 API/并行框架。新版以 POSCARKIT 现有入口、pycalphad 0.11.2 API 和新回归用例为准。

## 2. 最小数据接口

| 对象（拟定名） | 最少字段 | 边界 |
|---|---|---|
| `SiteTemplate` | 晶胞、基元坐标、`site_id → sublattice_id`、扩胞因子、原点、显式 TDB 亚晶格映射 | 元素标记可重复，不用标记元素识别亚晶格。首版支持对角非等轴超胞；一般超胞矩阵后续扩展。 |
| `EqPoint` | TDB/hash、solver/version、`T_K/P_Pa/X_bulk`、相集、求解模式、整体 `GM_J_per_mol_atom`、状态/告警、`instances[]` | 整体 `GM` 不复制给子相。缺值用 `null`，不填零。 |
| `PhaseInstance` | 相名、原始 `vertex`（诊断用）、局部 `NP`/`X_local`、按亚晶格和物种键入的 `Y`、可选扫描 `branch_id` | `vertex`、`PHASE#n` 不作跨点身份。保留同名相的多个实例，不按相名覆写。 |
| 结构清单 | 来源相实例、模板/hash、位点标签、目标与整数计数、总体计量误差、引擎/seed、相关目标/误差、POSCAR hash | 文件按元素重排后仍能按坐标找回标签。`SOFData` 继续兼容 CSV/Pandat/Thermo-Calc；只有选定单个实例才投影到现有单相接口。 |

先用有版本字段的 JSON 做可复验输入输出；CSV 是给人看的明细表，不作唯一数据源。不要求建数据库。

## 3. 实施分期

### M0 整改现有测试与固定公开行为 **[主管验收完成]**

- [x] `supercell` 斜晶胞和非等轴扩胞：公开命令配独立晶格及坐标验收，修复默认后端。
- [x] `modeling --enable-sqs` 与 shuffle：用公开 POSCAR 验收坐标占位、整数补差、seed、结构数量及 SQS v1 组内近邻。
- [x] `import-to-model` 与 `thermo`：用 CSV/XLSX 和小 TDB，验收真实结构、单/多温 JSON、TOML 后续消费及定量热力学产物。
- [x] CLI 安装入口及开发测试命令已和发布 CI 对齐。验收实跑与失败反例记录在 §7。

### M1：SOF 反推、共享位点映射与短程有序分析

#### M1a：先交付 SOF 反推与共享位点映射 **[主管验收完成]**

**已确认架构：复用 `Struct` 作为内存结构，pymatgen 仅用于新功能的 POSCAR/CONTCAR 文件 I/O。** 不另外引入一套结构对象，也不把映射、计数或 SRO 计算放进 `SimplePoscar`。

- [x] `SiteTemplate` 根据基元坐标、原点和扩胞因子提供带标签的超胞位点，可供生成与模板 SRO 接入。映射按实际晶格计算周期距离，在距离上限内做一对一匹配，再按模板组和元素计数。[共享位点模板](../../../src/modeling/site_geometry.py) · [SOF 反推](../../../src/modeling/sof_infer.py)
- [x] `sof-infer` 输出每组元素计数、占位比例、目标差（实际减目标）、距离统计和原子到位点的对应。首版要求显式给出超胞分数原点与原点约定，含 B2。重复、未匹配或存在近等代价的完整配对时，JSON 给出位点诊断，分组占位留空。[命令与模板示例](../../../README.md#infer-sofs--从结构反推占位)
- [x] POSCAR/CONTCAR 适配器从 `infer` 可选依赖按需调用 pymatgen，逐位点转换到 `Struct`，保留物种、坐标、顺序和约束。核心 API 直接接收 `Struct`。用带显式原点的斜晶胞、周期换像及归档弛豫结构验收。[§7 主管验收记录](#m1a-主管验收记录)

#### M1b：接入 Warren–Cowley 短程有序（SRO）**[主管验收完成]**

功能依据是现有 [Warren–Cowley 脚本](../../../scripts/sro_warren_cowley.py)。它用 OVITO 按距离排序，以累计近邻数划壳（FCC 为 `0,12,18,42,54`），按全胞成分计算有向元素对的 `α`，并导出 TXT、CSV 和热图。保留这项用户功能，原脚本先留作对照，不把 OVITO 或其插件引入正式依赖。

- [x] 提供 `poscarkit sro` 与可从 `Struct` 调用的 API，支持批量 POSCAR/CONTCAR。无模板时按输入结构实际晶格度量和坐标按每中心累计邻居数划壳；传模板时用 M1a 映射元素并投到模板索引，在理想 expanded lattice/site graph 上固定壳层参考，使弛豫前后可比。映射失败不会回退到实际距离模式。壳层边界切开近简并邻居时返回诊断。
- [x] 用 ASE 周期近邻表保留周期像重数，逐中心按距离排序并至少生成末壳后一条邻居以核验边界；坐标先周期归一化，cutoff 按容量扩展。导出有向元素对、模板起止 group/site、位点索引和 image translation。请求壳层命中同一位点的非零周期自像时明确提示放大超胞或减少壳层，不当作独立位点。
- [x] 报告经典 `αᵢⱼ = 1 − P(j|i)/cⱼ`（无量纲）：行是中心元素，列是邻居元素；负值表示相对全胞浓度富集，正值表示贫化；未定义项序列化为 JSON `null`。JSON/CSV 记录累计边界、距离口径、条件概率、全胞浓度和有向计数。全胞 `cⱼ` 与 M2 有限胞 `R`、固定 SOF 的 `S` 分开标注；α 作为诊断量，不单独用于方法排序。未实现热图，旧 OVITO 脚本仅作参考。

实施顺序为 **M1a 独立验收 → M1b 配对计数与 SRO 表格 / CLI**。M2 可复用已验收的模板计数，不等热图、GUI 或旧 OVITO 脚本迁移完成。

### M2 SOF-SQS-v2 升级 **[主管验收完成]**

- [x] 通用核心按 `SiteTemplate` 识别位点组，支持 B2/L1₂、1–2 个位点组及 2–7 种目标元素。联合整数化守住组容量、全胞总数和各组允许物种。不可行的严格计数请求报告元素残差及超胞建议。[核心实现](../../../src/modeling/sof_sqs.py)
- [x] 新路径复用 `Struct` 并由 pymatgen 写 POSCAR。所有对照采用全自由原子，模板和 manifest 与构型一起保存，可由 `sof-infer` 和 `sro` 直接回读。VASP 的 `INCAR/KPOINTS/POTCAR` 由 `ht-vasp` 处理。
- [x] 在 `壳层 × 起点亚晶格 × 终点亚晶格` 的共同图上计算成对频率，优化时只对同组中的不同物种尝试交换。固定组内不同位点采用无放回概率 `n_i(n_j-δ_ij)/(N_s(N_s-1))`，跨组采用占位比例乘积。图保留周期像重数，并在请求壳层含周期自像时给出诊断。
- [x] `--compare-methods` 生成普通 SQS、SOF-shuffle 和 v2，并统一计算有限胞 `S` 和 `R`。报告全胞、组内及跨组误差、尝试交换次数、可获得的目标评估次数和耗时，并按保持模板位点组的对称操作汇总构型数。M2 优化对象为二体配对频率。
- [x] 验收显式 v2 后，CLI、Python 工作流、GUI 和 REPL 中的 SQS 默认引擎已切至 v2。旧引擎可选 `--sqs-engine v1` 并保留历史文件名与默认预算，源码版本为 `05c348f`。基础安装已包含 v2 的文件读写和对称分析依赖，见 README 的运行与迁移说明。[建模说明](../../../README.md#sof-sqs-v2-and-matched-controls--sof-sqs-v2-与配对构型)

### M3：pycalphad 单点、子相回代与建模交接

- [ ] 加 `src/calphad/` 适配器，首测 `pycalphad==0.11.2`，作为可选依赖，惰性导入。显式检查 TDB 的元素、相、已声明温区、成分余量和压力；常规全相集与 `phase-restricted` 诊断各自标识。基于当前 `Model` 的独立变量/物种顺序读取 `Y`，不用固定的 `dof[3:]` 或下标按元素列表硬拼。`VA` 等非原子占位显式校验；全 VA 记账子晶格须在物理成分核算后再做建模映射，真空位或化合物物种未支持时停止，不能隐式删掉。
- [ ] 用 `NP>10⁻⁸` 作为首版可配置活跃阈值，保留原始活跃/不活跃信息并检查 `ΣNP≈1`、`ΣNP_k X_k≈X_bulk`、各亚晶格 `ΣY≈1` 及从 `Y` 回算 `X_k`。区分单组、多相、同相多个局部成分、同成分不同占位等情况。超过容差、解为空或不同选择均合理时须返回状态，不默认取 `argmax(NP)`。
- [ ] 对多组用每个实例的 `X_k/Y_k` 独立整数化/建模；可选把精确的 `X_k` 放回同 TDB、同 `T/P/相集` 重算并报告是否还有分支。回代是逐点诊断，不假设“所有子叶都不再分解”；整数化后另记成分偏移，不能用取整后的新平衡替代原 NP。需要局部 `g_k` 时按同一参考用明确的固定 `Y` 评价，不把 `calculate(points=Y)` 写成独立平衡求解。
- [ ] 在有效相量、单位与成分均可比，且忽略界面和相干应变时，可输出各子相**每原子标量**的近似汇总，例如 `Σ_k NP_k (e_SOF,k − e_ordinary,k)`，其中 `e=E_cell/N_atoms`，`NP_k` 是原子摩尔相分数。逐支结果与取整后的总质量残差仍分别报告；不把平均 SOF 建成均匀结构，不按 NP 直接平均弹性张量，也不把这个 0 K 近似叫做取 SOF 温度的自由能/弹性。

### M4：`StepStrategy` 出图与七元截面筛选

- [ ] 首版 `StepStrategy` 只接固定总体成分、固定压力、单一 T 扫描。`StepStrategy.do_map()` 加 `plot_step(..., set_nan_to_zero=False)` 可出相量预览；**连续的 `NP/X/Y` 图和导出表以关联后的相实例为准**。取路径解的适配层带版本检查，不用某次 `get_data()` 列名、首个 phase 或温度行去重来识别分支。复杂 `x,y` 耦合成分用满足约束的逐点 `equilibrium`，不把多变量笛卡尔积当成目标截面。
- [ ] 按基础相名分组，用 `X_local/Y/NP` 对相邻点做一对一全局匹配；以门槛/虚节点允许出生、消失、歧义和无法匹配，绝不强连。只有模型及模板允许的等价置换才用于匹配：B2 先验证等价映射，L1₂ 的 `1a/3c` 不互换。保留 raw slot 与 tracked branch；同温多个共存实例和不同路径重复到达的数值节点分别处理，不能合并所有同温行。缺失处断线；若画相名汇总 `NP`，仅在该温度确有收敛结果且相不存在时可标 0。
- [ ] 在两端、分支出生/消失两侧和候选温度用独立单点复核。检查 TDB 分段节点、缩小步长和反向扫描；路径终止、覆盖失败或与单点相量/分支数不相符时标断点，回到独立单点。`StepStrategy` 不修复真实分相或 TDB 中不连续的 `G(T)`，不靠平滑把它们画没。回用[B2 曲线换位档案](../../../../em-tdb-v2/build/BCC-Al-Nb-Ti-V-scoped-Nb-Ti-omitted/physical-attribution-20260917/forward-5K.json)、[旧 B2 诊断说明](../../../../em-tdb-v2/docs/diagnostics/pycalphad-物理归因实验状态-20260917.md)及[分支诊断代码](../../../../em-tdb-v2/scripts/branch_matching.py)作为测试依据，不硬接 `em-tdb-v2` 脚本。

## 4. 可直接组合的工作流

| 工作流 | 从哪里来 → 交付什么 | 实施次序 |
|---|---|---|
| 1. 已有 SOF 建模 | 手工配置或 TC/Pandat 文件 → 整数化 → v2 POSCAR + 计数清单 | M1–M2，复用 `import-to-model` |
| 2. 反推与保型验收 | 普通/SOF POSCAR 或弛豫 CONTCAR + 模板 → 实际 `1a/3c` 或 `1a/1b` 占位、跨位点/歧义告警 | M1 |
| 3. TDB 单点到配对结构 | 指定 TDB、成分和温度 → 选定局部相实例 → 同总成分、同超胞的普通 SQS 和 SOF-SQS + 双目标评分 | M3 的最小端到端交付 |
| 4. 多相/同相两支建模 | 体相平衡 → 分别对子相建配对结构 → 分支级指标、可选指定基准的标量加权 | M3 |
| 5. 温度扫描出图与挑点 | 固定总体成分的 T 扫描 → `NP/X/Y` 分支图和候选温度 → 单点复核后导出结构 | M4 |
| 6. 七元 `x–y` 截面候选 | 约束成分网格 → 单点批量相/相量/占位筛选 → 候选表与整数化可行性；不自动冻结 | M4 |
| 7. 同一点比较两库 | 旧库与 IF7 用相同条件读相集和 SOF → 标记匹配/不匹配；只为对应母相、同实际整数成分生成配对 | M4 后组合，无需再写求解器 |
| 8. 超胞/seed 选型再交 DFT | 同一个目标 SOF → 多个超胞和 seed 的计量误差、相关误差、去重和耗时 → 一小组结构清单交 `ht-vasp` | M2 起；DFT 另给预算与授权 |
| 9. 对照构型与弛豫前后 SRO | 普通 SQS / SOF-shuffle / SOF-SQS-v2 的 POSCAR、CONTCAR → 同一模板壳层下的配对计数、Warren–Cowley 表与热图 | M1b；与 `sof-infer` 联用，区分占位总数与近邻排布 |

第一版不为每种工作流单独写 CLI。扩展 `modeling`，增加 `sof-infer`、`sro` 和 `calphad point / step / slice / to-model`，由这些入口组合（参数仅示意）。

```text
calphad point --tdb … --temperature 973 --composition Al=…,Ti=…,Zr=… --out eq.json
calphad to-model --input eq.json --instance … --template … --factors 2 2 4 --compare-normal
sof-infer --input CONTCAR --template template.json --target occupancy.json
sro --input POSCAR CONTCAR --template template.json --outdir sro-report
calphad step --tdb … --composition … --temperature-range … --outdir …
```

## 5. 新功能的最小验收矩阵

本节随 M1–M4 的公开功能逐步启用。M0 的现有功能整改见 §7。每项从公开命令或工作流执行，直接核对用户读取的结构、表格、相实例或错误信息。

| 用户用法 | 最小输入 | 验收结果与参考来源 |
|---|---|---|
| M1a 从已有结构反推 SOF | 一份已知占位的小胞，重排原子行并跨周期边界；另给歧义或重复位点输入 | `sof-infer` 的逐组计数与预先给定的几何和占位表一致。歧义或重复位点有清楚提示，不去重后继续输出唯一 SOF。 |
| M1b 按壳层比较 SRO | `2×2×2` 理想等原子 B2 `AB`，使用前两壳并重排、跨周期移动原子行；另给无效壳层输入 | 从 `sro` 的公开表格手算对账：8 个 A 中心的第一壳有 64 条 A→B，第二壳有 48 条 A→A（计周期像重数）。两壳的 `α_AB` 应分别为 `−1` 和 `+1`，且不随重排或周期换像改变。无效壳层有明确诊断。另抽检 Al–Ti–Zr 归档的理想胞与已弛豫结构，确认输出记载实际使用的壳层口径。 |
| M2 获取公平配对结构 | 两组共享 Al 的小胞和一个七元素输入，另给总成分或组容量不可满足的请求 | 独立读取两种 POSCAR，核对总成分、晶胞、SOF 组内计数和新路径默认的全自由原子。用手算或独立小胞枚举复核双方 `S`、`R` 分数和组间贡献。目标不可行时报告计量误差或可选超胞。 |
| M3 同名相分支建模 | 单组和同相两组各一例，以独立 pycalphad 单点及人工核算建立参考。真实回放可用 IF-v0 973 K 富 Ti 点和 `Al0.75Ti0.125Zr0.125` | 单支能直接生成配对结构。两支结果各自保留 `NP/X/Y`，满足质量守恒。用户选定一支后按局部成分建模，未选择时给出可选分支。 |
| M4 用温扫图选点 | 一条求解器返回的相实例顺序发生交换且含缺测区间的短扫描 | 导出的图表数据按实际相状态延续，缺测处断线。选取图中几个温度，用独立单点核对每支 `NP/X/Y`。 |
| 安装后运行入口 | 基础安装与启用 `calphad` 的安装各跑一个功能实例 | 基础安装能建模。启用扩展的安装能读 TDB 并交付可回读的结果。 |

本机以 `python -m pytest tests/ -ra --tb=short` 复跑用例，发版沿用 CI 的 pytest 入口。v2 切换默认前用 32/64 原子三元档案回放，分别核对小胞枚举参考值和相同预算下的分数范围。反推另抽检已弛豫结构，温扫另抽检已有 B2 正反扫记录。验收使用现有计算产物。[三元对照档案](../../../../repro-atat-phaseforge/results/literature-if-20261119/sof-sqs-comparison/comparison.json) · [发版 CI](../../../.github/workflows/release.yml)

## 6. 独立保留 IF 七元原型：低成本，先做有范围的版本

可以继续走 IF，不必等全部 `sqs-mix` 完成；第一份命名为 **`IF7-scoped-v0`（候选，非生产）**，不覆盖 IF-v0 或旧库。先清点七元素 unary、21 个二元的可继承参数和母相模型；**同名相、同名 SGTE 函数不代表同一参考态或同一 CEF**。逐项区分原评估继承、ORB 推断、明确假设及缺失，并写明温度域。遇到必要 unary/端元不兼容，不拿 0 参数补齐后宣称可靠七元库；有用的缺项可以在独立的受限相/端点近似版本试算，清楚标记。

先做旧库与兼容来源的只读覆盖盘点，再选**一个能输出非平凡 SOF 的母相/子晶格模型**和少量代表状态。用已核对的二元参数作底，缺的项只做小范围 ORB/ATAT 局部候选；PhaseForgePlus 仅在有独立物理约束能检验改善时启用。不把七元素组合乘法扩成全 CEF：例如完整 1:3 七元素端元已经是 49 项，还未计混合项。初版验收只要求**可加载、保留的二元切片回放、少量七元单点的 `NP/X/Y` 守恒、来源与缺项可追溯**。已有可用 TDB 经实际筛选即可确定有条件候选，不等 IF7；IF7 可用后再做同点对照。它负责便宜地给出**候选和模型差异**；最终相稳定、SOF 真实性及 0 K 静态弹性分别用独立证据和正式计算验收。

证据入口：[IF-v0 说明及两支回代](../../../../repro-atat-phaseforge/results/literature-if-20261119/README.md) · [比较脚本与原结论](../../../../repro-atat-phaseforge/reports/planc-altizr-sof-sqs-comparison-20261120.md) · [POSCARKIT 现有建模入口](../../../src/workflow/modeling.py) · [现有 SOF 输入 IR](../../../src/io/ir.py) · [L4 提交清单](../../../../ht-vasp/data/sqs_mixing/tdb-sqs-campaign-20261117/noncr-recovery-20261123/submissions.json)。

## 7. 测试质量审查

### 原始质量基线

2026-11-23，POSCARKIT 审查代理在 `839c02d` 的干净副本、Linux / Python 3.12.11 上按发版入口运行 `python -m pytest tests/ -v --tb=short -rs`。**167 通过、3 跳过、0 失败，64.49 秒。** 跳过为无显示环境的 GUI 整模块、缺 `config.toml` 的 import 输出测试、缺 `ref_tdb/test1.tdb` 的 thermo 用例。README/CLAUDE 的 `unittest discover tests` 只发现 96 项。上述跳过与漏收均由本轮自含夹具和统一 pytest 入口解决。[原 CI 日志](/tmp/poscarkit-audit.uw8DqsWz/pytest.log#L190) · [发版 CI](../../../.github/workflows/release.yml#L60)

### 已复现的用户故障

用单 Si 斜晶胞走 `python main.py supercell --poscar … --factors 2 3 1 --outdir …`。母胞三条晶格向量是 `[[3,0,0],[1,4,0],[0.5,0.5,5]] Å`。按三条基矢分别放大，手算应得到 `[[6,0,0],[3,12,0],[0.5,0.5,5]] Å`。独立读回显示，默认后端输出的是 `[[6,0,0],[2,12,0],[1,1.5,5]] Å`，`--by-ase` 的输出与手算相符。两条命令都退出 `0`，都返回 6 原子和 `360 Å³`。现有主流程测试用正交母胞和等轴扩胞，只核对原子数、注释和文件，能漏过这种会传给后续计算的晶格错误。[现有超胞断言](../../../tests/modeling/test_supercell.py#L38) · [默认后端](../../../src/modeling/supercell.py#L46)

### 现有用例的取舍

| 功能 | 审查发现与整改依据 |
|---|---|
| SOF 建模与 SQS | 旧 `test_rounding_adjustment_needed` 实际输入原本就得到 `8/8/8`，并未触发补差；旧 seed 测试忽略坐标身份，seed 未生效也可通过；旧 SQS workflow 只查返回路径。均已替换为终端命令与实际 POSCAR/CSV 的坐标及近邻产物验收。保留精确计数与无效 SOF 的可观察行为。[新 SQS/shuffle workflow](../../../tests/workflow/test_modeling.py#L60) |
| SOF 导入与 CLI | 保留导入后 `Co/Cu/Ni` 规范符号和来源表中已知数值的断言。现有温度精确匹配和近邻匹配都预期首行，固定返回首行也能过。CLI 多用人工 `Namespace` 直接调用 handler。无温度用例在干净环境因缺配置先返回 `1`，可在温度校验失效时通过。按真实参数运行，用第二个温度、有效配置和实际错误信息验证选择与报错。[导入工作流](../../../tests/workflow/test_import_to_model.py#L38) · [温度匹配](../../../tests/ref_data/test_ref_data.py#L145) · [CLI 用例](../../../tests/cli/test_cli.py#L528) |
| 热力学 | 保留纯物质零构型熵和已知混合熵的断言。旧 ΔG 用例只检查数组形状和数值有限，有限常量也可通过；已由公开 CLI 和解析公式验收真实温度、自由能、构型熵及单位。[熵断言](../../../tests/thermo/test_sconf.py#L15) · [新 thermodynamic workflow](../../../tests/workflow/test_thermo.py#L39) · [CSV 输出](../../../src/workflow/thermo.py#L124) |
| POSCAR 操作 | 保留同晶胞样例中元素和坐标不同的比较用例。合并主要查原子数，拆分夹具中 `note` 与 `symbol` 恰好同组，物种被换或错误分组仍可能通过。用独立读回的物种与周期坐标集合，以及可区分 `note` 和 `symbol` 的输入验收。[结构比较与文件操作](../../../tests/modeling/test_simple_poscar.py#L86) |
| 配位、切片和 slab | 手构 Fe–O 的 `CN=6/4`、热扰动后保持 40 层、周期展开后的层高与原子数均值得保留。切割用例沿用生产 `scaled_basis()` 计算预期原子数，错误基底可能同时改变输入和答案。切片配位只查产物路径。slab 应从实际 POSCAR 核对层数、真空和固定层，特别是 `--fix-layers 1`，现有代码路径可能固定两层而表格仍写一层。[Fe–O 配位](../../../tests/modeling/test_countcn.py#L65) · [切割守恒](../../../tests/modeling/test_slice.py#L258) · [切片配位](../../../tests/workflow/test_slice_to_countcn.py#L40) · [约束生成](../../../src/modeling/surface.py#L361) · [固定层表格](../../../src/modeling/surface.py#L495) |
| GUI 与工具 | 保留配置保存后由 `tomllib` 读回的行为检查。GUI 颜色、控件类和 stub 状态，以及仅断言 `Scale:` 字样的进度条用例，适合从核心套件清理。安装版用文档给出的命令做一次实际操作，当前包声明缺 README 示例中的 `poscarkit` 入口。[GUI 保存](../../../tests/gui/test_gui.py#L285) · [进度用例](../../../tests/utils/test_progress.py#L193) · [包声明](../../../pyproject.toml#L38) |

### M0 首批整改

| 顺序 | 用户用法 | 应验收的结果 |
|---|---|---|
| 1 | `supercell` 斜晶胞非等轴扩胞 | 用上面的已复现反例录入回归。用 `pymatgen` 构造并读回单 Si 结构，两种后端均与手算的晶格和六个周期平移像比较。首个回归应在现有默认后端报出晶格差异。 |
| 2 | `modeling --enable-sqs` 与 shuffle | 选一个两组共享元素的 L1₂ 小超胞，以已知母胞位置表核对真实 POSCAR 的晶胞、逐组物种计数和整数化 CSV。用一个确实需要补差的输入验组容量。shuffle 按坐标和物种核对同 seed 的可重现性及实际输出件数。v1 SQS 用独立小胞枚举核对组内近邻对，并用同计数但故意偏聚的构型核查断言。 |
| 3 | `import-to-model` 导入两温度 | 以 `2×2×2` L1₂ 为例，两温度都为 `Al12Ti20`，`1a` 分别填满 Ti 和 Al。按实际 CSV/XLSX 运行到 POSCAR，独立核对两温度的 `1a/3c` 占位。复用夹具验 `print` 的 JSON、`save-config` 的 TOML 及一个缺温度的报错，令有效路径分别到达对应操作。 |
| 4 | `thermo` 生成热力学表和图 | 用参考态固定为零、位点比 `1:3` 的二元输入，`x_A=1/4`，两个温度。令 `AA/AB/BA/BB` 的端元分别为 `1000/2000/3000/6000 + 2T`（J/mol-atom）。用化学计量手算 `S*=−R(¼ ln ¼ + ¾ ln ¾)`，核对 `G_random=4375+(2−S*)T`、`H_random=4375 J/mol-atom`、`S_random=S*−2 J/(mol-atom·K)`。有序与同成分随机占位两行的 `S_conf_real` 应为 `0` 和 `S*`。核对 CSV 的温度与单位、PNG 可解码，并验证缺必需端元时的报错。 |

首批用例已替代同一错误对应的旧弱断言。结构分析仍保留手算配位、层数、原子守恒与约束的代表性测试。TDB 相平衡到结构的行为随 M3 验收，温扫分支出图随 M4 验收，见 §5。


### M0 主管验收记录

2026-11-24 从源码基线 `839c02d` 切至分支 `m0/user-facing-regressions`，由两位代理分别施工。主管再独立复现并审查：

- **斜晶胞扩胞**：默认后端曾把行晶格基矢按错的矩阵方向扩展；例如 `2×3×1` 的 6 原子 Si 胞体积仍正确但晶格错。新测试先在修复前得到 1 失败/1 通过，随后修正默认矩阵乘法，两个公开后端均按手算晶格和六个坐标像通过。
- **整数补差**：8 个 1a 位点的未取整计数 `1.51/1.45/1.39/1.34/2.31` 按最邻近取整只占 7 位，正确应为 `2/2/1/1/2`。旧算法增加了 Al 而非 Ti；POSCAR 实际占位与独立计数因此报错。改为增加数量时选择最大正余数，减少数量时选择最大负余数后，构型和整数 CSV 对账一致。
- **导入温度对齐**：两个同总体成分、但局部亚晶格占位不同的温点在 CSV 与多表 XLSX 中逆序，旧 reader 把 1000/2000 K 两个构型交换。现按共同行温键关联；对 `pymatgen` 读回的结构按 L1₂ 坐标核验逐组计数。单温 `-o print` 继续输出 JSON 对象，多温输出一个按请求顺序排列的 JSON 数组。`save-config` 生成的文件另由真实 modeling 命令消费。
- **热力学与建模**：独立公式核对温度行、端元权重、部分/全随机化的构型熵、ΔG/ΔH/ΔS 单位与 CSV，PNG 解码成功；缺端元正常报错。shuffle 测试按坐标↔物种验同 seed 复现和不同 seed 构型，SQS v1 仅对其承诺的独立亚晶格配对统计验收，没有把它当成跨组 v2。重复的私有 `model` 实现测试及只有 `isfinite` 断言的 deltaG 模块测试已由更高层产物验收替代。
- **综合结果**：主管在干净的 Python 3.12 editable 安装中重跑完整修改后测试套件，**159 passed, 1 skipped, 0 failed，36.44 秒**。仅跳过依赖桌面显示的 Tk GUI 集成；新增无界面 GUI/配置行为仍由测试覆盖。`pip check` 无依赖冲突。Warning 是 pymatgen 对无固定自由度 selective flag 的解析提示及既有多进程 fork 告警。

M0 质量要求已作为后续验收惯例：面向用户通过公开命令或 workflow 验收其真实产物；用独立计数/几何/解析公式作预期；具体错误产物必须能令用例失败；不因内部实现细节而测试或门控。
00

### M1a 主管验收记录

2026-11-24，Luna 交付 M1a。新增 7 个测试均通过公开命令读取实际结构文件，核验已知分组占位、非零目标差及错误报告。主管另打包 wheel，在仓库目录外调用安装后的 `poscarkit sof-infer`，独立核验带显式原点的 24 原子斜胞和两组 64 原子归档。直接调用 `Struct` 接口也返回了预期计数，运行时未加载 pymatgen。[公开行为测试](../../../tests/modeling/test_sof_infer.py) · [独立验收日志](/tmp/poscarkit-m1a-accept.pmIKeB/final-cli-audit.log)

| 归档结构 | 反推 `1a` | 反推 `3c` | CONTCAR 最大位点偏移 (Å) |
|---|---|---|---:|
| SOF-SQS-v2 seed 11 | Ti14Zr2 | Al48 | 0.04441 |
| 普通 SQS repeat 5 | Al13Ti2Zr1 | Al35Ti12Zr1 | 0.15046 |

两组弛豫前后的分组计数均与初始母晶格上的独立计数一致。重合原子、等代价配对和越界位移均生成明确诊断，缺少原点时报出所需字段。全套测试 **166 通过，1 跳过，0 失败**。跳过的是需要桌面显示的 Tk GUI 模块。[全套 pytest 日志](/tmp/poscarkit-m1a-accept.pmIKeB/full-suite.log)

### M1b 主管验收记录

2026-11-24，主管用独立生成的 B2 `2×2×2` 周期结构验收公开 `sro` 命令。`--nneigh 0 8 14` 的手算结果为第一壳 `Al→Ti=-1`、第二壳 `Al→Ti=+1`、第二壳 `Al→Al=-1`，`Ti` 中心的对称结果也一致。重排原子行并跨周期边界后，JSON 壳层、α 和 pair counts 不变。带 M1a 模板时，第一壳 `A→B` 有 64 条有向边，第二壳 `A→A` 有 48 条有向边；弛豫前后均使用 `template_ideal_expanded_lattice_and_sites` 口径。

另用 64 原子 Al–Ti–Zr 归档的 SOF-SQS-v2 初始 POSCAR 和弛豫 CONTCAR 做模板模式回读，两者均成功，元素/亚晶格 group 配对和四壳距离口径可对齐。无模板模式下，构造一个小位移的 B2 CONTCAR，结果按实际距离重新排序并保留变化。`1×1×1` 小胞请求第二壳时，程序返回 `invalid_self_image`，没有把同一原子的周期像作为普通独立位点；边界切开等距邻居和模板映射失败也分别返回诊断状态。

本轮新增 6 个公开 CLI 测试，复核输出 JSON/CSV、α 符号、周期像位移、模板 group 计数和失败状态。独立主管运行全套测试 **172 通过，1 跳过，0 失败**。未将 OVITO 或 `WarrenCowleyParameters` 加入正式依赖，热图和旧脚本迁移保留为后续可选工作。[M1b 公开测试](../../../tests/modeling/test_sro_cli.py) · [全套 pytest 日志](/tmp/poscarkit-m1b-accept/full-suite.log)

### M2 主管验收记录

从含 M0、M1a、M1b 的本地 `main`（`05c348f`）切出 `m2/sof-sqs-v2`，由 Luna 实施 v2 核心及公开行为用例。主管用独立的整数晶格偏移枚举周期有向边，从 POSCAR 回读占位并重算各方法分数。验收了 **51 个构型**，其中 36 个来自 4 个 Al–Ti–Zr 归档输入的三方法回放，其余覆盖共享 Al 的 B2、七元素 B2 和单组小胞。逐个核对晶胞、总计数、SOF 组计数、自由度和逐壳 `S/R` 分数。[独立验收汇总](/tmp/poscarkit-m2-accept.naGyky/final-51/independent-audit.json)

24 原子 B2 的两组分别固定 `Al10Ti2` 和 `Al11Zr1`。枚举 792 种合法排布得到分组 `S` 最低误差 **0.55318 个百分点**。在 seed 3 上，SOF-shuffle 为 **1.29038**，v2 为 **0.55318**。跨组部分也由 **0.92593** 降至 **0.23148** 个百分点。另用 192 个独立对称置换核验种子、等价类与重复成员。严格计数请求 `Al9Ti3Zr4` 保持逐组容量，`Ti9` 超过允许的 8 个位置时明确报错。非零原点、周期自像和不完整壳层也经过真实命令验收。[小胞枚举](/tmp/poscarkit-m2-accept.naGyky/exact-reference.json) · [边界与去重验收](/tmp/poscarkit-m2-accept.naGyky/edges-final/edges-audit.json)

切至默认 v2 后，实际运行了 Tk 建模表单、REPL、双温度 CSV 导入及独立安装的 Linux wheel。修复了内联 TOML 的 SOF 写回，导出配置可再次建模。显式 v1 的分组及整胞文件名保持兼容。Xvfb 下全套 **234 通过**，新测试以实际 POSCAR、清单、诊断和可消费的配置为验收对象。[全套 pytest 日志](/tmp/poscarkit-m2-accept.naGyky/full-suite-final.log) · [公开测试](../../../tests/workflow/test_sof_sqs_v2.py)
