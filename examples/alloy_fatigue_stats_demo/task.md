# 最小调用示例（合成钛合金疲劳寿命数据集 — 仅作接口演示）

> **声明**：本目录为完全独立构造的合成示范用例，仅用于演示 `scripts/run_skill.py` 的输入契约与三步工作流，不代表正式评测案例或预制答案。

## 场景说明

材料实验室对增材制造 Ti-6Al-4V 试样实施三种热处理工艺（`AsBuilt`、`Annealed`、`HIP`），记录表面粗糙度 `ra_um`、内部孔隙率 `porosity_pct`、抗拉强度 `uts_mpa`、疲劳循环寿命 `fatigue_kcycles` 及未声明单位的辅助指标 `acoustic_index`。数据中刻意包含缺失标记 `NA`、低于检出限 `<LOD`、真实零孔隙率 `0`、1 条完全重复记录及高周离群点，用于验证：

1. 缺失、`<LOD`、真实零、重复与离群点（Tukey IQR / MAD）的非破坏性分离审计；
2. 偏态疲劳寿命指标自动路由至 `Median [Q1, Q3]` + Kruskal-Wallis `H` + Dunn 事后检验（Holm & BH-FDR），对称抗拉强度指标按前提路由方差分析；
3. 连续指标相关性（Pearson `r` / Spearman `ρ`）与 OLS 多元回归（`R²`、VIF、HC3、残差正态性）；
4. 终审阶段 `audit --autofix` 核对图文数值一致性与无损字节收口（`<= 20,500 B`）。

## 示例调用命令

```bash
python3 -B scripts/run_skill.py analyze --input examples/alloy_fatigue_stats_demo --work /tmp/demo_work --output /tmp/demo_out
python3 -B scripts/run_skill.py audit --input examples/alloy_fatigue_stats_demo --work /tmp/demo_work --output /tmp/demo_out --autofix
```
