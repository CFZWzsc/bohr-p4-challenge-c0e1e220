# SAMPL 五元组、无偏效应量与图文终审核查手册

本手册与 `scripts/stat_sampl_workbench/prose_table_auditor.py` 及 `scripts/stat_sampl_workbench/sampl_inference_core.py` 配套，用于在终审告警或深度解读时快速核对统计口径。

## 1. SAMPL 统计推断强制五元组口径

每一项主检验、事后两两比较、相关与多元回归结论，均须在报告与 `result.json` 中齐备以下五要素：

1. **分组有效样本量与分布适配描述量**：
   - 明示总样本 `N`、各组有效 `n` 与缺失/左删失/哨兵数；绝不将缺失值、哨兵码或 `<LOD` 置零参与计算。
   - 正态且对称分布：主报 `Mean ± SD`（附解析 95% CI 与单位）。
   - 偏态或 Shapiro-Wilk / Jarque-Bera 拒绝正态分布：必须主报 `Median [Q1, Q3]` 与 `IQR`（可附参考均值，但绝不能仅报 `Mean ± SD`）。
2. **前提检验统计量与路由理由**：
   - 列出各组正态性检验名称、统计量与精确 `p`，以及中位数中心 Brown-Forsythe Levene 检验的 `F` 值与精确 `p`。
   - 明确说明为何选择参数、异方差稳健（Welch）或非参数秩方法，以及为何拒绝被排除的方法（例如三组及以上绝不使用两样本 `t` 检验）。
3. **检验统计量、精确自由度与精确双侧 `p` 值**：
   - 同步给出统计量符号与值（`t`、`U`、`F`、`F_welch`、`H`、`W`、`χ²`）及精确自由度（Welch 检验保留小数自由度，Mann-Whitney / Dunn 标明 `n1, n2`）。
   - `p >= 0.001` 保留 3–4 位小数精确写出；`p < 0.001` 写为 `p < 0.001 (exact: 3.18e-06)`。
   - **禁止写法**：裸 `NS`、`n.s.`、裸 `p < 0.05` / `p > 0.05`（非讨论检验水准规则语境）以及截断的 `p = 0.000`。
4. **无偏标准化效应量与 95% 置信区间**：
   - 两组参数：Hedges' `g`（小样本无偏校正）+ 均值差 95% CI（附 Cohen's `d`）。
   - 两组非参数：rank-biserial `r` 与 **Cliff's `δ`** + 固定种子 `42` 自助法 95% CI + Hodges-Lehmann 位置差 95% CI。
   - 三组及以上齐方差正态：**无偏 `ω²` (`omega_sq`)** 与 `η_p²` + 自助法 95% CI。
   - 三组及以上异方差正态：**`est_omega_sq_welch`**（辅以 Alexander-Govern 校验与 `η_p²`）+ 自助法 95% CI。
   - 三组及以上非正态：**`ε²` (`epsilon_sq`)**（辅以 `η_H²`）+ 自助法 95% CI。
   - 配对设计：Cohen's `d_z` 或匹配 rank-biserial `r` + 95% CI。
   - 分类列联表：Cramér's `V` + 自助法 95% CI；`2×2` 表同步输出 **Odds Ratio** 及 Woolf/Haldane 95% CI。
   - 连续相关与多元 OLS：Pearson `r` / Spearman `ρ` + Fisher-z 95% CI；OLS 输出 `R²`、调整 `R²`、`RMSE`、`MAE`、标准化 `β*` 与各系数解析 95% CI + HC3 稳健 `p`。
   - **区间语义**：`ci95` 必须有序（`lo <= hi`）且覆盖点估计，明确表示总体参数估计精度，而非个体观测值范围。
5. **多重比较校正**：
   - 检验家族规模 `m >= 2`（多结局检验、事后两两比较、相关矩阵）必须同时给出 **Holm-Bonferroni (`p_holm`)** 与 **BH-FDR (`q_bh`)**。

## 2. 终审错误码速查与无损修复策略

| 终审错误码 | 触发原因 | 修复动作 |
|---|---|---|
| `MISSING_CONTRACT_PATH_FILE` | 契约声明的报告或图件路径在 `/app/output/` 不存在或为空 | 检查 `analysis_brief.md` 声明文件名并用 `write_file` 落盘 |
| `CONTRACT_TYPE_MISMATCH` | `path` 键填入长文本或 `object`/`list` 类型错位 | 路径键仅保留相对文件名，其余严格匹配声明类型 |
| `SAMPL_SKEWED_MEAN_SD_ONLY` | 偏态指标仅报 `Mean ± SD` 缺失 `Median [Q1, Q3]` / `IQR` | 补齐中位数与四分位距主报告 |
| `SAMPL_BARE_P_OR_NS` | 正文或 JSON 出现裸 `NS` 或无精确 `p` 值的阈值简写 | 改为精确双侧 `p = ...` 或 `p < 0.001 (exact: ...)` |
| `PARITY_PVALUE_MISMATCH` | 正文 `p` 值与计算表偏差 `> 0.002` | 按 `/app/work/analysis_brief.md` 核准精确数值 |
| `CAUSAL_OVERCLAIM` / `FORBIDDEN_APPROVAL_CLAIM` / `UNGROUNDED_EXTERNAL_DOI` | 非否定语境出现因果证明、未授权外部批准或输入外 DOI | 改为审慎关联表述并删除未出现于输入的外部链接 |
| `INPUT_FILE_MUTATED` | `/input` 文件相对 Stage-1 发生变更 | 确保全流程严格只读消费 `/input` |
