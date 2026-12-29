# 前提检验路由矩阵、敏感性对照与 SQLite 语义审计规范

本手册定义 `tabular_sqlite_sniffer.py` 与 `sampl_inference_core.py` 的确定性决策路径。

## 1. 统计方法自动路由决策表

| 研究设计 | 前提判定条件 | 自动路由主检验 | 配套效应量与区间 | 事后与交叉验证 |
|---|---|---|---|---|
| 独立两组 (`k=2`) | 两组均正态且 Brown-Forsythe Levene `p >= 0.05` | Student 独立样本 `t` (`df = n1+n2-2`) | Hedges' `g` + 95% CI；均值差 `t` 区间 | 与 Mann-Whitney `U` 做参数/非参数敏感性对照 |
| 独立两组异方差 | 两组均正态且 Levene `p < 0.05` | Welch `t`（Welch-Satterthwaite 小数 `df`） | Hedges' `g` + 95% CI；Welch 均值差区间 | 同上 |
| 独立两组偏态/非正态 | 任一组 Shapiro-Wilk/Jarque-Bera `p < 0.05` 或 `|skew| >= 1` | Mann-Whitney `U`（双侧、并列校正） | rank-biserial `r` + 自助法 95% CI；HL 位置差 | 与 Welch `t` 交叉对照并主报 `Median [Q1, Q3]` |
| 独立多组 (`k>=3`) 正态齐方差 | 各组正态且 Levene `p >= 0.05` | 单因素 ANOVA (`df = [k-1, N-k]`) | `η_p²` (`ω²` 附注) + 自助法 95% CI | 两两 Student `t` + Holm/BH；Kruskal-Wallis 交叉对照 |
| 独立多组正态异方差 | 各组正态且 Levene `p < 0.05` | Welch 单因素 ANOVA（小数 `df2`） | `η_p²` + 自助法 95% CI | 两两 Welch `t` + Holm/BH；Kruskal-Wallis 交叉对照 |
| 独立多组偏态/非正态 | 任一组非正态或偏态 | Kruskal-Wallis `H`（并列校正，`df = k-1`） | `ε² = (H-k+1)/(N-k)` + 自助法 95% CI | Dunn 并列校正两两检验 + Holm/BH；ANOVA 对照 |
| 配对前后测 | 差值正态 vs 差值非正态 | 配对 `t` (`df=n-1`) / Wilcoxon 符号秩 | Cohen's `d_z` / 配对 rank-biserial `r` + 95% CI | 参数与非参数互为敏感性验证 |
| 分类列联表 (`r×c`) | 2×2 且最小期望频数 `< 5` 用 Fisher，否则皮尔逊卡方 | Fisher 精确双侧检验 / Pearson `χ²` | Cramér's `V` + 自助法 95% CI | 全家族 Holm/BH 校正 |
| 连续多变量（无分组因子） | `>= 3` 数值列（如 Concrete-1030 强度预测） | Pearson `r` + Spearman `ρ` + OLS 多元回归 | `r` / `ρ` (Fisher-z CI)；OLS `R²`、调整 `R²`、`β` 与 `β*` | VIF 多重共线性、HC3 稳健标准误、残差正态与 Breusch-Pagan 检验 |
| 退化护栏 | 任一组 `n < 3` 或全组方差 `≈ 0` | 标记 `not_estimable`（绝不伪造 `p` 值） | 输出 `null` 并记录退化原因 | 若全部主检验不可估则降级为 `partial` |

## 2. 四层敏感性分析规范

1. **重复记录敏感性**：同步审计全行完全重复与主键/样本 ID 重复；原始数据非破坏性保留，当重复数 `> 0` 时自动重跑去重子集并核对显著性方向是否翻转。
2. **离群点敏感性**：联合 Tukey `1.5×IQR` 围栏与 Iglewicz-Hoaglin 修正 Z 值（`0.6745·|x-median|/MAD > 3.5`）标记离群行；绝不静默删点，同时报告去离群后的检验统计量、精确 `p` 与 OLS `R²` 变化。
3. **参数-非参数方法敏感性**：每项双组/多组/配对主检验均自动附带异族替代检验（如 Mann-Whitney 附 Welch `t`，ANOVA 附 Kruskal-Wallis），验证统计结论对分布假设的稳健性。
4. **左删失与真实零值分离**：明确分流 SQL `NULL`、空串、`NA/NaN` 占位词、哨兵值（如 `-999`）、`<LOD`/`ND`/`BLQ` 与真实数值 `0`，零插补且保留极端/罕见零值供人工复核。

## 3. 只读 SQLite 数据库与多格式解析规范

- **严格只读连接**：通过 `sqlite3` URI `mode=ro` 与 `PRAGMA query_only = ON` 打开 `.db`/`.sqlite` 文件，绝不写回或修改原始输入文件。
- **元数据与存储类型审计**：自动执行 `sqlite_master`、`PRAGMA table_info`、`PRAGMA foreign_key_list`、`PRAGMA foreign_key_check` 及逐列 `SELECT typeof(col), COUNT(*) GROUP BY typeof(col)`，精确捕获声明为数值型却存储为 `TEXT` 的字段污染，并完整写入 `repro_manifest.json` 的 SQL 日志。
- **无膨胀外键关联**：当事实表存在指向维表的外键时，通过 `LEFT JOIN` 附加人类可读分组名称，并强制断言关联后行数与原表行数严格相等（若行数膨胀则拒绝关联并告警）。
- **无第三方库降级**：所有可选依赖（`numpy`/`scipy`/`matplotlib`/`openpyxl`/`yaml`）均经异常捕获隔离；缺少 `openpyxl` 时使用纯标准库 `zipfile` + `ElementTree` 解析 `.xlsx`，缺少 `scipy` 时使用纯标准库连分式不完全 Beta/Gamma 与 Acklam 逆正态计算精确双侧 `p` 值与分位数。
