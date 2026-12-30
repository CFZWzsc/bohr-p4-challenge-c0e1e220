# 假设路由决策表、OLS 诊断、敏感性与 SQLite 只读审计规范

本手册记录 `tabular_sqlite_sniffer.py`、`sampl_inference_core.py` 与 `diagnostic_plotter.py` 的确定性算法与降级逻辑。

## 1. 前提感知统计路由决策矩阵

| 数据结构 | 前提检验判据 | 路由主检验 | 主/副效应量与区间 | 事后比较与交叉对照 |
|---|---|---|---|---|
| 独立两组 (`k=2`) 正态齐方差 | 两组正态且 Brown-Forsythe Levene `p >= 0.05` | Student 独立样本 `t` (`df = n1+n2-2`) | Hedges' `g`（附 Cohen's `d`）+ 均值差 95% CI | Mann-Whitney `U` 参数/非参数对照 |
| 独立两组正态异方差 | 两组正态且 Levene `p < 0.05` | Welch `t`（Welch-Satterthwaite 小数 `df`） | Hedges' `g` + Welch 均值差 95% CI | 同上 |
| 独立两组非正态/偏态或单组零方差 | Shapiro-Wilk/JB `p < 0.05`、`\|skew\| >= 1` 或单臂 `SD = 0` | Mann-Whitney `U`（双侧、并列校正） | rank-biserial `r` + **Cliff's `δ`** + 自助法 95% CI；HL 位移 | Welch `t` 对照（零方差臂时仅跑非参数） |
| 独立多组 (`k>=3`) 正态齐方差 | 各组正态且 Levene `p >= 0.05` | 单因素 ANOVA (`df = [k-1, N-k]`) | **`ω²` (`omega_sq`)** + `η_p²` + 自助法 95% CI | 两两 Student `t` + Holm/BH；Kruskal-Wallis 对照 |
| 独立多组正态异方差 | 各组正态且 Levene `p < 0.05` | Welch 单因素 ANOVA（小数 `df2`） | **`est_omega_sq_welch`** + Alexander-Govern 交叉校验 + 95% CI | Games-Howell / Welch 两两 `t` + Holm/BH |
| 独立多组非正态或单臂零方差 | 任一组非正态/偏态或单臂 `SD = 0` | Kruskal-Wallis `H`（并列校正，`df = k-1`） | **`ε²` (`epsilon_sq`)** + `η_H²` + 自助法 95% CI | Dunn 并列校正两两检验（附 `r` 与 Cliff's `δ`）+ Holm/BH |
| 配对前后测 | 差值正态 vs 差值非正态 | 配对 `t` (`df = n-1`) / Wilcoxon 符号秩 | Cohen's `d_z` / 匹配 `r` + 95% CI | 参数与非参数互证 |
| 分类列联表 (`r×c`) | `2×2` 且最小期望 `< 5` 用 Fisher，否则 Pearson `χ²` | Fisher 精确双侧 / Pearson `χ²` | Cramér's `V` + `2×2` Odds Ratio（Woolf/Haldane 95% CI） | 全家族 Holm/BH 校正 |
| 多维连续表 | `>= 3` 数值变量 | 目标优先 Pearson `r` / Spearman `ρ` + 多元 OLS | `R²`、`adj_R²`、`RMSE`、`MAE`、标准化 `β*`、系数 95% CI | **HC3 稳健标准误、VIF、Breusch-Pagan、Cook's D (`4/n`)** + 双敏感性重拟合 |
| 不可估护栏 | 任一组 `n < 3` 或全组方差 `<= 1e-12` | `not_estimable`（拒绝伪造 `p` 值） | `null` 并写明退化原因 | 全部主检验不可估时诚实标 `partial` |

## 2. 六类质量分流与多维敏感性

1. **缺失 / `<LOD` / 哨兵 / 真零分离**：分层计数 SQL `NULL`、空串 `""`、占位词、`Inf`、左删失 `<LOD`/`ND`/`BLQ`、哨兵码（`-999`/`9999`）与真实数值 `0`；结合列名启发式区分合理配比/工艺零值（如矿渣、减水剂、掺杂量）与生物学/物理罕见异常零值（如长度/重量为 `0`，标注待人工复核）。
2. **去重敏感性**：同时审计全行重复与主键重复，保留原始观测并自动重跑去重子集核验显著性方向是否翻转。
3. **离群点与高影响点敏感性**：分组检验联合 Tukey `1.5×IQR` 与 MAD（`|z|>3.5`）重跑去离群视图；多元 OLS 同步输出**去残差离群 OLS** 与 **去高 Cook's D（`D_i > 4/n`）OLS** 的 `R²` 与 `RMSE` 变化。
4. **参数-非参数交叉验证**：每项独立或配对主检验自动附带异族替代检验，验证统计结论对分布假设的稳健性。

## 3. 只读 SQLite、可视化 QA 与无依赖回退

- **只读与损坏隔离**：通过 `sqlite3` URI `mode=ro` 与 `PRAGMA query_only = ON` 打开 `.db`/`.sqlite`/`.sqlite3`，完整记录 `sqlite_master`、`PRAGMA table_info`、`PRAGMA foreign_key_list`、`PRAGMA foreign_key_check`、`typeof()` 及无膨胀 `LEFT JOIN` 查询日志；损坏数据库经 `sqlite3.DatabaseError` 捕获隔离，不影响同目录其他数据表分析。
- **发表级图件与字体回退**：`diagnostic_plotter.py` 自动探测系统 CJK 字体（`Noto Sans CJK SC` / `SimHei` / `Microsoft YaHei` 等），无中文字体时安全回退 ASCII 标签避免方块乱码；强制 `svg.fonttype = 'none'`、`pdf.fonttype = 42`、`axes.unicode_minus = False`、Okabe-Ito 色盲友好配色与白底 300-DPI **RGB** PNG，并在缺失 `matplotlib` 时通过纯标准库渲染合法白底 RGB PNG 与可编辑 `<text>` SVG。
- **离线全回退**：`numpy`、`scipy`、`matplotlib`、`PIL`、`openpyxl`、`pyyaml` 均受 `try/except` 保护；精简容器无第三方库时仍可依靠纯标准库完成 OOXML `.xlsx` 解析、精确 `t`/`F`/`χ²`/Fisher/OLS/VIF/HC3/Cook's D 计算与矢量出图。
