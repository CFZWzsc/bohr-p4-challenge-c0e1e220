# 最小调用示例（合成钛合金疲劳寿命数据集 — 仅作接口演示）

> **声明**：本目录为完全独立构造的合成示范用例，仅用于演示 `scripts/run_skill.py` 的输入契约与五回合工作流，不代表正式评测案例或预制答案。

## 场景说明

材料实验室对增材制造 Ti-6Al-4V 试样实施三种热处理工艺（`AsBuilt`、`Annealed`、`HIP`），记录表面粗糙度 `ra_um`、内部孔隙率 `porosity_pct`、抗拉强度 `uts_mpa`、疲劳循环寿命 `fatigue_kcycles` 及未声明单位的辅助指标 `acoustic_index`。数据中刻意植入缺失标记 `NA`、左删失 `<LOD`、真实零孔隙率 `0`、完全重复记录与高周离群点，用于演示：

1. 六类数据质量非破坏性分离审计（缺失、`<LOD`、哨兵、真零、重复与 Tukey IQR / MAD 离群点）及行号/主键定位；
2. 偏态疲劳寿命指标自动路由至 `Median [Q1, Q3]` + Kruskal-Wallis `H`（`ε²`）+ Dunn 事后检验（Holm & BH-FDR，附 Cliff's `δ`），对称抗拉强度指标按前提路由方差分析（无偏 `ω²`）；
3. 目标优先连续变量相关（Pearson `r` / Spearman `ρ`）与多元 OLS 回归（`R²`、`RMSE`、`VIF`、`HC3`、`Breusch-Pagan`、`Cook's D` 与双重敏感性）；
4. 独立复跑脚本 `reproduce_analysis.py`、白底 300-DPI RGB PNG + 可编辑 SVG + PDF 出图以及非破坏性终审 `audit --autofix`（`result.json <= 20,500 B`）。

## 示例调用命令

```bash
python3 -B scripts/run_skill.py analyze --input examples/alloy_fatigue_stats_demo --work /tmp/demo_work --output /tmp/demo_out
python3 -B scripts/run_skill.py audit --input examples/alloy_fatigue_stats_demo --work /tmp/demo_work --output /tmp/demo_out --autofix
```
