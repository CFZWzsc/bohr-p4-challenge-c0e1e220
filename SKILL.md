---
name: stat-sampl-sqlite-interpreter
description: 面向科研表格（CSV/TSV/JSON/JSONL/XLSX/内联记录）与只读 SQLite 数据库的离线确定性统计推断、六类数据质量审计、SAMPL 五元组检验、多元 OLS 诊断与发表级制图工作台。用于自动完成前提假设路由、无偏效应量与 95% 置信区间、多重校正、敏感性复算、图文数值对账并交付契约完备的 result.json 与深度中文科研统计报告。
---

# 科研统计剖析、SAMPL 五元组与可复核解读工作台

本工作台采用“确定性离线引擎 + 模型领域深度解读 + 非破坏性终审”三层解耦架构：
- 第 1 回合由 Python 引擎一次落盘多源入库审计、六类质量行号定位、SAMPL 五元组推断、多元 OLS 诊断、发表级多格式图件与独立复跑脚本，并将全部结果汇总为两份高信噪比工作简报；
- 第 3–4 回合由模型基于简报直接 `write_file` 撰写回应题面全部追问的六节深度中文报告与契约完备的 `/app/output/result.json`；
- 第 5 回合经非破坏性终审校验输入不可变性、声明路径存在性、SAMPL 口径与无损字节收口后立即收束。

## 一、强制五回合工作流与工具纪律（严禁早停与壳命令空转）

### 工具使用硬性禁令
- **严禁低效探测命令**：禁止运行 `ls`、`list_dir`、`cat`、`head`、`tail`、`wc`、`find`、`grep`、`sed`、`powershell` 或 `python3 -c`；
- **严禁壳脚本拼装产物**：禁止使用 `python3 - <<'EOF'` heredoc 或在 `/app/output` 自写任何补丁脚本/辅助脚本修改 `result.json` 或报告；
- **严禁重复读取与二进制打开**：禁止查阅 `/skills/weekly-skill/scripts/*` 源码，禁止打开 `.db`/`.sqlite`/`.xlsx`/`.png` 二进制文件，禁止在读完双简报后再回头读取 `/app/output/*.csv`、`result.json` 或 `repro_manifest.json`；
- **严禁跳过定制报告**：第 3 步与第 4 步必须执行（不可用第 1 步生成的机械草稿直接交卷），且全部通过 `write_file` 顺序落盘。

### 标准 5 回合收口流程
1. **回合 1 — 确定性全量计算、出图与简报构建**：执行单条离线命令（stdout 恒 `<= 2 KB`，同步写入早期保底 `result.json` 与全部 CSV/图件/复跑脚本）：
   ```bash
   python3 -B /skills/weekly-skill/scripts/run_skill.py analyze --input /input --work /app/work --output /app/output
   ```
2. **回合 2 — 单回合并行读完两份简报**：并行调用 `read_file` 一次性读取 `/app/work/analysis_brief.md` 与 `/app/work/context_pack.txt`，锁定：
   - `task.md` 提出的每一项分析问题、数据字典单位口径及 SQLite 只读查询日志；
   - 各数据表六类清洗异常的行号/主键值定位与归属元信息；
   - 主次指标分组描述统计、前提检验结果、SAMPL 五元组、事后校正、敏感性对照及 OLS 诊断；
   - `output_contract` 全部根键名称、声明类型、自定义路径文件名及合法 `status` 枚举。
3. **回合 3 — 必写六节深度中文统计解读报告（`write_file`）**：写出至简报声明的报告路径（如 `/app/output/statistical-report.md` 或 `/app/output/analysis_report.md`），依次覆盖：
   - ① 数据来源、SQLite 语义与字段口径（含 `typeof()` 文本数值、外键关联与未声明单位清单）；
   - ② 六类数据质量清洗账本（逐项列出行号/主键定位、工艺真零 vs 疑似异常零判断、绝不静默删行或填零）；
   - ③ 分布适配描述统计（偏态指标主报 `Median [Q1, Q3]` 与 `IQR`，正态指标报 `Mean ± SD`，附 `n` 与单位）；
   - ④ 前提检验与方法路由理由（列明 Shapiro-Wilk/JB 与 Brown-Forsythe Levene 统计量与精确 `p`，说明采用与被拒方法）；
   - ⑤ SAMPL 五元组、事后 Holm/BH 校正、多维敏感性与多元 OLS（HC3/VIF/Breusch-Pagan/Cook's D）；
   - ⑥ 统计显著与实际意义区分、参数 95% CI 语义、图件选型与被拒图型理由、独立中文图注及待人工确认项。
4. **回合 4 — 必写结构化 `/app/output/result.json`（`write_file`）**：写出紧凑且根键平铺的 `/app/output/result.json`（预算 `<= 20,500 B`），严格对齐 `case_id`、全部 `output_contract` 键类型、合法完成态枚举、逐字来源定位及与报告一致的统计数值。
5. **回合 5 — 非破坏性终审并立即停止**：执行单条终审命令（恒退出码 `0`，永不覆写报告正文，自动校验输入 SHA-256 不可变性、声明路径存在性、SAMPL 与诚信守卫并执行分表保底无损压缩）：
   ```bash
   python3 -B /skills/weekly-skill/scripts/run_skill.py audit --input /input --work /app/work --output /app/output --autofix
   ```
   看到 `"audit_ok":true` 且 `"missing_path_files":[]` 后**立即停止全部工具调用**，用 6–10 句精炼中文给出核心统计结论、效应量与 95% CI、敏感性稳健性及关键不确定性。

## 二、多源只读入库与六类数据质量审计规范

- **异构数据统一只读解析**：
  - 表格文件：支持 CSV/TSV（自动识别 `,`/`\t`/`;` 分隔符与 `UTF-8`/`GB18030`/`Latin-1` 编码）、JSON/JSONL、XLSX（含纯标准库 OOXML 回退）及 `case.json` 内联数组与内联数据字典；
  - 只读 SQLite：采用 URI `mode=ro` 叠加 `PRAGMA query_only=ON`，逐表审计 `sqlite_master`、`PRAGMA table_info`、`PRAGMA foreign_key_list`、`PRAGMA foreign_key_check` 与逐列 `SELECT typeof(...)`，执行行数守恒的 `LEFT JOIN` 维表关联并完整记录只读 SQL 日志；
  - 损坏隔离：若某 `.sqlite` 文件损坏，捕获 `sqlite3.DatabaseError` 记为 `corrupt_sqlite` 并继续分析同目录其他有效数据表。
- **六类非破坏性质量分流（保留原值，绝不静默删点或填零）**：

| 质量类别 | 识别口径与定位输出 | 硬性统计禁令 |
|---|---|---|
| 1. 缺失值 | 分层统计 SQL `NULL`、空串 `""`、`NA/NaN/missing` 与 `Inf`，保留行号/主键定位及完整案例 `n` | 严禁静默填 `0`，严禁隐瞒缺失比例与删行量 |
| 2. 左删失 `<LOD` | 独立识别 `<0.05`、`<LOD`、`<LOQ`、`ND`/`BLQ`/`BDL`，记录计数与行定位 | 严禁并入普通缺失或静默置零 |
| 3. 哨兵编码 | 识别 `-999`/`-9999`/`9999`/`99999` 占位码并单独隔离计数与定位 | 严禁把哨兵码当作实测数值计入均值或回归 |
| 4. 真实数值零 | 完整保留合法观测 `0`，区分合理工艺/配比真零（矿渣、减水剂、掺杂量、孔隙率为 `0`）与疑似录入异常零（长度/重量为 `0`，标记待人工复核） | 严禁将真实零误判为缺失，亦严禁忽视生物学不可能的零值 |
| 5. 重复记录 | 双层核查全行完全重复与主键/ID 重复，保留原始快照并复算去重敏感性 | 严禁静默去重或放任重复记录虚增样本量 `n` |
| 6. 离群观测 | 联合 Tukey `1.5×IQR` 与 Iglewicz-Hoaglin MAD（`\|0.6745·(x-med)/MAD\| > 3.5`）标注离群行与原值，输出去离群敏感性 | 严禁静默删点，区分极端真实观测与录入错误 |

## 三、SAMPL 五元组、无偏效应量路由与多元 OLS 诊断

### 1. 分布适配描述与前提路由矩阵
- **描述口径**：Shapiro-Wilk（`n <= 5000`）/ Jarque-Bera 拒绝或 `|skew| >= 1` 的偏态变量，必须主报 **`Median [Q1, Q3]` 与 `IQR`**（可附均值作参照，绝不单报 `Mean ± SD`）；对称正态变量报 `Mean ± SD`（均附有效 `n`、95% CI 与单位，未声明单位标 `unstated`）。
- **两组独立（`k = 2`）**：
  - 双正态且 Brown-Forsythe Levene `p >= 0.05` → Student `t`（Hedges' `g` + 均值差 95% CI）；
  - 双正态但异方差（Levene `p < 0.05`）→ Welch `t`（Welch-Satterthwaite 小数 `df` + Hedges' `g` + 95% CI）；
  - 非正态/偏态或单组零方差 → Mann-Whitney `U`（**rank-biserial `r` + Cliff's `δ` + Hodges-Lehmann 位移** + 固定种子 `42` 自助法 95% CI）。
- **三组及以上（`k >= 3`，严禁塞进两样本 `t` 检验）**：
  - 全正态齐方差 → 单因素 ANOVA（**无偏 `ω²` (`omega_sq`)** 与 `η_p²` + 自助法 95% CI + 两两 Student `t`）；
  - 全正态异方差 → Welch ANOVA（**`est_omega_sq_welch`** + Alexander-Govern 校验 + Games-Howell/Welch 两两比较）；
  - 非正态/偏态或单臂零方差 → Kruskal-Wallis `H`（**`ε²` (`epsilon_sq`)** + 自助法 95% CI + **Dunn 并列校正两两检验**，附成对 `r` 与 Cliff's `δ`）。
- **配对与分类设计**：配对差值按正态性路由配对 `t`（Cohen's `d_z`）或 Wilcoxon 符号秩（匹配 `r`）；列联表按最小期望频数 `< 5` 路由 `2×2` Fisher 精确检验或 Pearson `χ²`（Cramér's `V` + `2×2` Odds Ratio 95% CI）。
- **多维连续表（目标优先相关 + 全诊断 OLS）**：
  - 先计算全部自变量与主响应变量的 Pearson `r`（Fisher-z CI）与 Spearman `ρ`，并全家族施加 Holm 与 BH 校正；
  - 拟合多元 OLS 并同步报告 `R²`、`adj_R²`、`RMSE`、`MAE`、标准化 `β*`、**HC3 稳健标准误与 `p` 值**、逐项 **VIF**、**Breusch-Pagan** 异方差检验、残差正态性、**Cook's D（`4/n` 阈值与高影响行定位）**及**去残差离群 + 去高 Cook's D 双重敏感性重拟合**。

### 2. 精确 `p` 值、多重校正与三重敏感性
- **精确双侧 `p` 值**：报告检验统计量、精确 `df` 与精确双侧 `p` 值；极小值写为 `p < 0.001 (exact: 2.13e-04)`，**严禁裸写 `NS`、`n.s.`、非规则语境的裸 `p < 0.05` 或截断的 `p = 0.0`**。
- **多重比较校正**：凡同一家族检验数 `m >= 2`（多结局主检验、事后两两比较、相关矩阵），同步给出 **Holm-Bonferroni (`p_holm`)** 与 **BH-FDR (`q_bh`)**。
- **敏感性闭环**：每项分组主检验自动附带参数-非参数交叉验证、去重敏感性与去离群敏感性，核验核心结论方向是否稳健。

## 四、`output_contract` 键别名映射、交付产物与发表级出图

| 契约根键与常见别名 | 期望类型与填充约束 |
|---|---|
| `case_id` / `status` | 精确复刻输入 `case_id`；`status` 对齐契约完成态枚举（未限定时正常可解取 `success`，声明 `answered`/`complete` 则精确对齐，严禁自降为 `partial`） |
| `summary` / `interpretation` | `summary` 为精炼主结论文本；`interpretation` 为含统计 vs 实际意义、路由理由、敏感性与局限的结构化对象 |
| `cleaning_audit` / `cleaning_summary` / `data_quality_audit` | 对象，含各表六类质量计数、行号/主键定位、SQLite 审计与未声明单位清单 |
| `descriptive_stats` / `assumption_checks` | 数组，完整保留各表分组/总体描述统计与正态性/Levene 齐性结果 |
| `inferential_tests` / `sampl_tests` / `pairwise_posthoc` / `sensitivity_analysis` | 数组，保留 SAMPL 五元组、无偏效应量、95% CI、Holm/BH 校正、事后比较与敏感性结果 |
| `effect_sizes` / `confidence_intervals` / `ols_regression` / `correlations` | `effect_sizes`/`ols_regression`/`correlations` 为数组；`confidence_intervals` 为对象并声明总体参数区间口径 |
| `visualization_audit` / `figure_qa` | 对象，记录 300-DPI、白底 `RGB`、Okabe-Ito 配色、`svg.fonttype='none'`、`pdf.fonttype=42`、选图及被拒图型理由 |
| `report_path` / `figure_png_path` / `figure_svg_path` / `figure_pdf_path` | **仅填准确相对文件名**（禁止填长摘要），且文件必须在 `/app/output/` 下真实非空，SVG 必含 `<text>` |
| `evidence` / `sources` / `uncertainties` / `reproducibility` | `evidence` 含来源定位与三态标记（`reported`/`not_reported`/`not_applicable`）；`uncertainties` 含待确认项；`reproducibility` 含 `seed=42` 与版本 |

- **同源多格式图件与复现**：`/app/output/` 同步交付白底 300-DPI **RGB** `diagnostic_figure.png`、可编辑 `<text>` `diagnostic_figure.svg`、伴随 `diagnostic_figure.pdf`（自动探测 CJK 字体并无乱码回退，选箱线散点/趋势散点而拒柱图+SE）、`cleaning_ledger.csv`、`statistical_results_table.csv`、`repro_manifest.json`（64 位 SHA-256、库版本与 SQL 日志）及独立复跑脚本 `reproduce_analysis.py`。
- **分表保底无损收口（`<= 20,500 B`）**：多表场景按表轮询保底压缩，完整保留每张表核心指标、契约根键、逐字引文与来源定位，溢流项转存 `extended_notes_appendix.json`。

## 五、科学诚信红线、归属边界与异常退化表

- **解释与边界纪律**：
  - 明确 95% 置信区间刻画**总体参数估计精度**，绝非个体样本取值范围；
  - 严格区分统计显著与实际科研/工程意义，**严禁将 `p < 0.05` 写成“证明有效”或观察性因果断语**；
  - 仅在实测匹配 UCI Concrete(1030)、显式 Iris-Bezdek(150) 变体或 Wine(178) 快照时如实记录归属，**严禁重标历史论文旧基线，严禁声称 Lin 批准了新案例，严禁引用输入之外的外部 DOI 或 `zotero://` 链接**；
  - 本工作台不承担实验方案设计、先验样本量/功效估算或论文代写。

| 异常或边界情形 | 确定性处置策略（恒退出码 `0`） |
|---|---|
| 任一组 `n < 3` 或全组零方差 | 标记 `not_estimable` 不伪造 `p` 值；全部主检验不可估时诚实标 `partial` |
| 单臂零方差但总体方差 `> 0` | 披露零方差组，跳过未定义参数方差比并稳健路由至 Kruskal-Wallis / Mann-Whitney |
| 单一 SQLite 损坏但存在其他有效表 | 记录 `corrupt_sqlite` 至审计与不确定性，不中断同目录其他数据表分析 |
| 缺失目录、空 `{}` 或全表不可读 | 输出诚实降级态（`missing_input`/`empty_input`/`insufficient_input`/`failed`），零编造 |

- **按需参考（仅终审报错或查口径细节时查阅，深度 = 1）**：`references/sampl_5tuple_checklist.md`、`references/assumption_routing_and_sensitivity.md`。
- **离线七场景自检**：`python3 -B /skills/weekly-skill/scripts/run_skill.py --selftest`
