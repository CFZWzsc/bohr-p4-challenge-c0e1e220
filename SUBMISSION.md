# Stat-SAMPL SQLite Workbench (R0032 Wave-2) 提交说明

## 好任务

在科研数据分析实践中，真正导致结果不可复核的往往不是算不出检验统计量，而是原始表格与 SQLite 数据库中的隐性数据质量陷阱与统计方法误用：缺失标记（SQL `NULL`、空串、`NA`）、左删失 `<LOD`、哨兵编码（如 `-999`）与真实数值 `0` 被混为一谈；整行或主键重复虚增样本量；偏态分布被机械地用 `Mean ± SD` 概括；多组数据被错误塞入两样本 `t` 检验；报告里只写 `NS` 或 `p < 0.05` 而缺失精确自由度、无偏效应量、95% 置信区间与多重比较校正；多变量回归缺少共线性（VIF）、异方差稳健标准误（HC3）与高影响点（Cook's D）诊断；以及正文文字与结果表格数字脱节。构建一套兼顾确定性计算、发表级多格式制图、独立复跑代码生成与非破坏性终审的离线工作台，可直接把异构实验数据转化为同行可复算、可核验的科研证据链。

## 好作品

本作品以清洁室六模块架构实现（`scripts/stat_sampl_workbench/` 搭配薄命令行入口 `scripts/run_skill.py`，零二进制提交文件，零联网依赖），形成“确定性入库与统计简报 → 领域深度中文解读 → 非破坏性终审收口”的标准五回合工作流：

1. **多源与只读 SQLite 六类质量剖析器（`tabular_sqlite_sniffer.py`）**：只读解析 CSV/TSV（自动探测分隔符与 `UTF-8`/`GB18030`/`Latin-1` 编码）、JSON/JSONL、XLSX（含纯标准库 OOXML 回退）、`case.json` 内联表/字典及 SQLite 数据库（`mode=ro` + `PRAGMA query_only=ON`）。完整记录 `PRAGMA table_info`、`foreign_key_list`、`foreign_key_check`、`typeof()` 文本数值污染审计与无膨胀 `LEFT JOIN` 日志，对损坏数据库实施安全隔离不中断同目录其他有效表；非破坏性分层定位缺失、`<LOD`、哨兵码、真值零（区分工艺真零与疑似异常零）、重复记录与 Tukey `1.5×IQR`/MAD 离群点，并产出 `/app/work/context_pack.txt` 与输入 SHA-256 不可变性快照。
2. **SAMPL 五元组与多元 OLS 诊断引擎（`sampl_inference_core.py`）**：内置纯标准库精确分布与矩阵求逆作为无第三方依赖回退，并在可用时启用向量化加速。按 Shapiro-Wilk/Jarque-Bera 与 Brown-Forsythe Levene 前提自动路由 Student/Welch `t`、Mann-Whitney `U`（含 **rank-biserial `r`、Cliff's `δ` 与 Hodges-Lehmann 位移**）、配对 `t`/Wilcoxon、单因素 ANOVA（**无偏 `ω²`** 与 `η_p²`）、Welch ANOVA（**`est_omega_sq_welch`** + Alexander-Govern 校验 + Games-Howell/Welch 两两比较）、Kruskal-Wallis `H`（**`ε²`** + Dunn 并列校正两两检验）及卡方/Fisher（Cramér's `V` + `2×2` Odds Ratio），全家族施加 **Holm-Bonferroni (`p_holm`) 与 BH-FDR (`q_bh`)** 校正；对多维连续表执行**目标响应优先相关矩阵**及含 `R²`、`adj_R²`、`RMSE`、`MAE`、**HC3 稳健标准误、VIF、Breusch-Pagan、残差正态性、Cook's D（`4/n` 阈值与行定位）**与双重去异常敏感性重拟合的 OLS 诊断，统一输出高信噪比 `/app/work/analysis_brief.md`。
3. **发表级多格式制图与独立复现脚本生成器（`diagnostic_plotter.py`）**：自动探测系统 CJK 字体并无乱码回退，输出白底 300-DPI **RGB** `diagnostic_figure.png`、可编辑 `<text>` 矢量 `diagnostic_figure.svg`（`svg.fonttype='none'`）与伴随 `diagnostic_figure.pdf`（`pdf.fonttype=42`），采用 Okabe-Ito 色盲友好配色与箱线散点/回归趋势双面板，并生成零宿主机路径的参数化独立复跑脚本 `reproduce_analysis.py`。
4. **非破坏性终审与分表保底无损压缩器（`prose_table_auditor.py`）**：永不覆写模型撰写的深度中文报告；自动提升误嵌套的 `output_contract` 键、对齐动态键别名与完成态枚举、校验 `/input` SHA-256 不可变性与声明路径文件存在性、执行带否定语境窗口保护的 SAMPL/数值对账/科研诚信审查，并通过多表轮询无损压缩确保 `result.json <= 20,500 B` 且完整保留每张表的核心记录、逐字引文与来源定位。

## 好效果

本提交包已通过离线七场景对抗自检（`scripts/run_skill.py --selftest`）、单包规范校验、三态冒烟测试及多表高规模脏 SQLite 压力检验（全部基于临时目录合成或隔离示范数据，不预制任何正式测试答案，也不虚构平台分数）：

- **7/7 清洁室对抗场景全通过**：验证（1）含外键与六类质量陷阱的只读 SQLite 偏态库自动路由至 Mann-Whitney `U` + Cliff's `δ` + RGB PNG/SVG/PDF + `reproduce_analysis.py`；（2）三组齐方差 ANOVA（`ω²`）、异方差 Welch ANOVA（`est_omega_sq_welch`）与单臂零方差 Kruskal-Wallis 稳健路由；（3）9 维连续表目标优先相关与 OLS `HC3`/`VIF`/`BP`/`Cook's D` 双重敏感性重拟合；（4）否定语境免责声明零误报放行与七类违规陷阱（偏态仅报均值、裸 `NS`、正文 `p` 值冲突、因果越界、未授权批准、输入外 DOI、`zotero://`）精准拦截；（5）缺失目录、空 `{}` 与损坏 SQLite 混排有效 CSV 全部以退出码 `0` 优雅降级；（6）42 KB 三表膨胀负载无损收口至 `<= 20,500 B` 且 100% 保留三张表、契约根键与逐字引文；（7）内联 `case.json` 表与嵌套契约键自动根层平铺且逐字节保留定制中文报告。
- **结构性能力增益**：在相同工具与预算约束下，本工作台将原本容易分散在多轮试探中的库表探查、清洗定位、前提路由、效应量置信区间与多格式制图收口为单轮确定性计算，让模型把全部推理预算集中于直面科研问题的深度中文解读与不确定性剖析。
