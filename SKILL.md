---
name: stat-sampl-sqlite-interpreter
description: 面向科研表格数据与只读 SQLite 库的确定性统计剖析、SAMPL 五元组推断、双格式诊断绘图及图文数值核对工作台。当任务需要对实验或基准数据执行字段清洗、前提路由检验、多重校正、敏感性分析、效应量与区间估计并交付契约完备的 result.json 与中文分析报告时调用。
---

# 科研统计剖析与图文一致性核对工作台

本工作台通过确定性 Python 引擎一次落盘类型完备的 `result.json`、精确契约路径的六节中文分析报告以及白底 300-DPI PNG + 可编辑矢量 SVG 诊断图，并借助图文数值对账终审彻底消除漏交付、类型错位与正文表格数值打架。

## 严格 5 回合收口纪律（杜绝低效探索与早停）

- **工具禁令**：严禁对 `/skills/weekly-skill/` 执行 `list_dir`；严禁 `read_file` 或 `grep` 翻阅 `scripts/*.py` 与 `references/*.md`；严禁另写临时统计辅助脚本；严禁以文本方式打开 `.db`/`.sqlite`/`.xlsx` 二进制文件。
- **回合 1（一键落盘全部契约文件）**：直接执行 `oneshot`（stdout 恒 `<= 2 KB`），一次性完成只读 SQLite/表格探查、行级清洗定位、主次数值变量前提路由与 SAMPL 五元组计算、多维敏感性、PNG/SVG 双格式诊断图、六节中文报告及 `result.json`：

```bash
python3 -B /skills/weekly-skill/scripts/run_skill.py oneshot --input /input --work /app/work --output /app/output
```

- **回合 2（单回合并行核验）**：并行 `read_file` 读取 `/input/case.json`、`/input/task.md`、`/app/work/dataset_profile.md` 与 `/app/work/inference_summary.md`，逐条对照题面目标、主次指标与异常行定位。
- **回合 3（按需深度补充）**：仅当 `task.md` 存在需要定制领域阐释的追问时，用 `write_file` 深化声明的报告文件（如 `statistical-report.md` 或 `analysis_report.md`）与 `result.json`，严格保留 `output_contract` 各键类型与计算表原值，杜绝泛化套话；若首轮产物已完整覆盖全部追问，直接跳过本回合。
- **回合 4（非破坏性终审并立即收束）**：执行终审校验（核验契约类型、声明路径文件存在性、SAMPL 规范、图文数值一致并无损压缩 `result.json <= 20,500 B`）：

```bash
python3 -B /skills/weekly-skill/scripts/run_skill.py audit --input /input --work /app/work --output /app/output --autofix
```

看到 `"ok":true`、`"audit_ok":true` 且 `"missing_path_files":[]` 后**立即停止全部工具调用**，输出 6–10 句精炼中文结论，列明主次指标检验方法、统计量与自由度、精确双侧 `p`、效应量与 95% CI、多重校正、敏感性稳健性及关键不确定性。

## 动态契约类型、路径文件与状态机规则

| 维度 | 强制执行规则 |
|---|---|
| `output_contract` 类型守卫 | 原样保留 `case_id`；`type=="path"`（如 `report_path`、`figure_png_path`、`figure_svg_path`）仅填准确文件名，严禁塞入摘要长文本；`visualization_audit` 等 `object` 键填字典；`list` 键填数组 |
| 声明路径硬门禁 | 凡 `output_contract` 声明的文件路径必须在 `/app/output/` 下真实存在且非空（SVG 须含可编辑 `<text>`），缺失即触发 `MISSING_CONTRACT_PATH_FILE` 报错 |
| 诚实三态与状态枚举 | 缺失/未声明单位严格区分 `reported` / `not_reported` / `not_applicable`，严禁置零或脑补；正常可解数据匹配契约完成态枚举（未限枚举取 `success`，声明 `answered`/`complete` 则精确对齐），严禁自降为 `partial` |
| 字节预算与动态归属 | `result.json <= 20,500 B`（无损压缩绝不删契约键、引文、定位与结论）；`repro_manifest.json` 存完整 64 位 SHA-256、种子 `42` 与只读 SQL 日志，仅在实际匹配 UCI Concrete-1030 / Iris-Bezdek-150 / Wine-178 时附对应归属，不重标旧基线 |

## 交付文件清单（`/app/output/`）

- `result.json`：含 `case_id`、全部 `output_contract` 类型对齐根键、清洗定位、描述与前提检验、SAMPL 五元组、效应量与 95% CI、可视化审计、具体中文解读与不确定性。
- 声明中文报告（如 `statistical-report.md` 或 `analysis_report.md`）：六节同源中文解读，与计算表逐项数值一致。
- `diagnostic_figure.png`（白底 300-DPI）与 `diagnostic_figure.svg`（`svg.fonttype='none'` 可编辑 `<text>`，Okabe-Ito 配色，遵循契约自定义文件名）。
- `cleaning_ledger.csv`、`statistical_results_table.csv` 与 `repro_manifest.json`（完整 64 位输入 SHA-256、库版本与 SQL 溯源）。

## SAMPL 五元组与七类科研审计红线

1. **分布匹配描述**：正态且对称指标用 `Mean ± SD`；凡 Shapiro-Wilk/Jarque-Bera 拒绝或偏态指标，必须主报 `Median [Q1, Q3]` 与 `IQR`（附样本量 `n` 与单位），禁止仅写均值±标准差。
2. **前提驱动路由与主次指标覆盖**：先做逐组正态性与 Brown-Forsythe 中位数 Levene 方差齐性检验——两组依次路由 Student `t` / Welch `t` / Mann-Whitney `U`；三组及以上路由单因素 ANOVA / Welch ANOVA / Kruskal-Wallis `H`（禁强塞两样本 `t`）；配对样本路由配对 `t` / Wilcoxon 符号秩；列联表路由卡方 / Fisher 精确检验；多维连续表跑 Pearson `r` / Spearman `ρ` 与含 `R²`、调整 `R²`、VIF、HC3 及残差检验的 OLS。主目标与次要数值变量同步分析并标明 `role`。
3. **五元组必全与图文数值一致**：每项推断齐备分组 `n`、前提统计量与 `p`、检验统计量 + 精确 `df` + 精确双侧 `p`（禁裸写 `NS`、`p<0.05` 或 `p=0`，极小值写作 `p < 0.001` 配科学计数法）、匹配标准化效应量 + 95% CI（明示区间度量总体参数精度而非个体取值范围），以及 **Holm-Bonferroni (`p_holm`)** 与 **BH-FDR (`q_bh`)** 校正；正文 `p` 值（误差 `<= 0.001`）、样本量、效应量与表格逐项一致。
4. **七类必查情形与敏感性**：非破坏性分流缺失/`<LOD`/真零/文本数值并保留行号与主键值；对重复记录与 Tukey `1.5×IQR`/MAD 离群点保留原值并附去重、去离群与参数-非参数敏感性对照；输出白底 300-DPI Okabe-Ito PNG 与可编辑 `<text>` SVG；只读 SQLite 审计表、视图、主键、外键与 `typeof()`。
5. **科学解释边界**：区分统计显著与实际意义，观察性数据严禁下“证明有效”等因果断语；本工具不负责实验方案设计、先验功效估算或论文代写。

## 异常处置与按需参考

| 异常情形 | 确定性处置 |
|---|---|
| 组内 `n < 3` 或零方差 `SD = 0` | 标记 `not_estimable` 不伪造 `p` 值；全部主检验不可估时诚实标 `partial` |
| 缺失输入或空 `{}` | 写入诚实 `missing_input` / `empty_input` 状态及报告并恒返回退出码 `0` |
| 数值列未声明物理单位 | 保留原列名与数值，标 `unstated` 写入 `uncertainties` 供人工确认 |

- 仅当终审出现具体错误码时按需查阅：`references/sampl_5tuple_checklist.md`、`references/assumption_routing_and_sensitivity.md`。
- 离线 6 场景对抗自检：`python3 -B /skills/weekly-skill/scripts/run_skill.py --selftest`
