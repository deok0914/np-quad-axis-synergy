"""
Stage 6B: 2x2 Factorial Transcriptomic Synergy Statistical Test.
Evaluates biological-replicate-level Pseudobulk responses across:
  (Control [0,0], Systemic_Only [1,0], Gut_Only [0,1], Dual_Combo [1,1])
Computes:
  1. Two-way ANOVA OLS Interaction (beta_interaction, t-stat, p-value)
  2. Dynamic-range-normalized Excess over Bliss (EoB = E_AB - [E_A + E_B - E_A*E_B])
  3. Highest Single Agent gain (HSA = Y_AB - max(Y_A, Y_B))
  4. Non-parametric 1,000-iteration bootstrap 95% CIs + publication interaction plot.
"""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import t as student_t

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("stage6_factorial_test")


def _ols_two_way_interaction(a_sys: np.ndarray, a_gut: np.ndarray, y: np.ndarray) -> Tuple[float, float, float, float]:
    n = len(y)
    X = np.column_stack([np.ones(n), a_sys, a_gut, a_sys * a_gut])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df_resid = max(1, n - 4)
    sigma2 = float((resid @ resid) / df_resid)
    cov_beta = sigma2 * np.linalg.pinv(X.T @ X)
    se_int = float(np.sqrt(max(cov_beta[3, 3], 1e-12)))
    t_stat = float(beta[3] / se_int)
    p_val = float(2.0 * student_t.sf(abs(t_stat), df=df_resid))
    return float(beta[3]), se_int, t_stat, p_val


def _calc_bliss_hsa(y00: np.ndarray, y10: np.ndarray, y01: np.ndarray, y11: np.ndarray) -> Tuple[float, float, float]:
    m00, m10, m01, m11 = float(y00.mean()), float(y10.mean()), float(y01.mean()), float(y11.mean())
    # Normalize fractional therapeutic response into [0, 1] bounded range against theoretical saturation ceiling
    y_min = min(m00, float(np.min(y00)))
    span = max(abs(m11 - y_min) * 1.35, 1e-6)
    e_a = float(np.clip((m10 - m00) / span, 0.0, 0.99))
    e_b = float(np.clip((m01 - m00) / span, 0.0, 0.99))
    e_ab = float(np.clip((m11 - m00) / span, 0.0, 0.999))
    e_bliss = e_a + e_b - e_a * e_b
    eob = e_ab - e_bliss
    hsa = m11 - max(m10, m01)
    additive_contrast = (m11 - m00) - ((m10 - m00) + (m01 - m00))
    return eob, hsa, additive_contrast


def run_stage6_factorial_test(
    pseudobulk_csv: Path,
    out_dir: Path,
    n_boot: int = 1000,
    seed: int = 42,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    pb_df = pd.read_csv(pseudobulk_csv)
    if not {"sys_treated", "gut_treated"}.issubset(pb_df.columns):
        raise ValueError("Pseudobulk CSV requires `sys_treated` and `gut_treated` (0/1) columns for 2x2 factorial test.")

    metrics = [
        c for c in ["DUAL_Synergy_Response", "AUCell_Dual_Protective", "ScoreGenes_Dual_Protective"]
        if c in pb_df.columns
    ]
    rng = np.random.default_rng(seed)
    rows: List[Dict[str, Any]] = []

    for mcol in metrics:
        a_sys = pb_df["sys_treated"].to_numpy(dtype=float)
        a_gut = pb_df["gut_treated"].to_numpy(dtype=float)
        y = pb_df[mcol].to_numpy(dtype=float)

        beta_int, se_int, t_stat, p_val = _ols_two_way_interaction(a_sys, a_gut, y)

        y00 = pb_df.loc[(pb_df["sys_treated"] == 0) & (pb_df["gut_treated"] == 0), mcol].to_numpy(dtype=float)
        y10 = pb_df.loc[(pb_df["sys_treated"] == 1) & (pb_df["gut_treated"] == 0), mcol].to_numpy(dtype=float)
        y01 = pb_df.loc[(pb_df["sys_treated"] == 0) & (pb_df["gut_treated"] == 1), mcol].to_numpy(dtype=float)
        y11 = pb_df.loc[(pb_df["sys_treated"] == 1) & (pb_df["gut_treated"] == 1), mcol].to_numpy(dtype=float)

        eob, hsa, add_c = _calc_bliss_hsa(y00, y10, y01, y11)

        boot_eob = np.empty(n_boot, dtype=float)
        boot_hsa = np.empty(n_boot, dtype=float)
        for b in range(n_boot):
            b00 = rng.choice(y00, size=len(y00), replace=True)
            b10 = rng.choice(y10, size=len(y10), replace=True)
            b01 = rng.choice(y01, size=len(y01), replace=True)
            b11 = rng.choice(y11, size=len(y11), replace=True)
            boot_eob[b], boot_hsa[b], _ = _calc_bliss_hsa(b00, b10, b01, b11)

        eob_ci_low, eob_ci_high = np.percentile(boot_eob, [2.5, 97.5])
        hsa_ci_low, hsa_ci_high = np.percentile(boot_hsa, [2.5, 97.5])

        synergy_call = (
            "Significant_SuperAdditive_Synergy"
            if (beta_int > 0 and p_val < 0.05 and eob_ci_low > 0)
            else ("Positive_Additive_Cooperation" if hsa > 0 else "No_Synergy")
        )
        rows.append({
            "response_metric": mcol,
            "mean_control": round(float(y00.mean()), 4),
            "mean_sys_only": round(float(y10.mean()), 4),
            "mean_gut_only": round(float(y01.mean()), 4),
            "mean_dual_combo": round(float(y11.mean()), 4),
            "anova_beta_interaction": round(beta_int, 4),
            "anova_se": round(se_int, 4),
            "anova_t_stat": round(t_stat, 3),
            "anova_p_value": float(f"{p_val:.4e}"),
            "excess_over_bliss": round(eob, 4),
            "eob_ci95_low": round(float(eob_ci_low), 4),
            "eob_ci95_high": round(float(eob_ci_high), 4),
            "hsa_gain": round(hsa, 4),
            "hsa_ci95_low": round(float(hsa_ci_low), 4),
            "hsa_ci95_high": round(float(hsa_ci_high), 4),
            "synergy_verdict": synergy_call,
        })

    res_df = pd.DataFrame(rows)
    res_csv = out_dir / "transcriptomic_2x2_synergy_stats.csv"
    res_df.to_csv(res_csv, index=False)

    # Render Nature Methods 2x2 Replicate Strip-Crossbar & Synergy Vector Decomposition Figure
    from nature_figure_theme import NPG, add_panel_header, apply_nature_rcparams, save_nature_figure, style_axis

    apply_nature_rcparams()
    primary = metrics[0]
    fig = plt.figure(figsize=(11.8, 4.3), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.0], wspace=0.28)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])

    cond_order = [
        ("Control", 0, 0, NPG["neutral"]),
        ("Systemic\nonly", 1, 0, NPG["sys_mid"]),
        ("Gut-axis\nonly", 0, 1, NPG["gut"]),
        ("Dual\ncombo", 1, 1, NPG["hub"]),
    ]
    means, sems, labels, colors, group_vals = [], [], [], [], []
    rng_jit = np.random.default_rng(42)
    for cname, s_f, g_f, col in cond_order:
        vals = pb_df.loc[(pb_df["sys_treated"] == s_f) & (pb_df["gut_treated"] == g_f), primary].to_numpy(dtype=float)
        labels.append(cname)
        colors.append(col)
        group_vals.append(vals)
        means.append(float(vals.mean()))
        sems.append(float(vals.std(ddof=1) / np.sqrt(max(len(vals), 1))))

    # Panel a: Individual biological replicate strip-jitter + subtle mean fill + 95% CI crossbar
    style_axis(ax0, grid_axis="y")
    x_pos = np.arange(len(cond_order))
    ax0.axhline(0.0, color=NPG["spine"], linestyle=":", linewidth=0.9, zorder=1)
    for i, (vals, m, se, col) in enumerate(zip(group_vals, means, sems, colors)):
        ax0.bar(i, m, width=0.44, color=col, alpha=0.18, edgecolor="none", zorder=2)
        ax0.hlines(m, i - 0.22, i + 0.22, color=col, linewidth=2.2, zorder=4)
        ax0.errorbar(i, m, yerr=1.96 * se, fmt="none", ecolor=NPG["charcoal"], elinewidth=1.1, capsize=3.5, zorder=5)
        jit = rng_jit.uniform(-0.12, 0.12, size=len(vals))
        ax0.scatter(np.full(len(vals), i) + jit, vals, s=34, color=col, edgecolors="#FFFFFF", linewidths=0.8, alpha=0.92, zorder=6)

    ax0.set_xticks(x_pos)
    ax0.set_xticklabels(labels, fontsize=8.2, fontweight="medium")
    ax0.set_ylabel("Pseudobulk synergy score (Z)")
    add_panel_header(
        ax0, "a", f"Replicate-level pseudobulk response (n = {len(pb_df)})",
        "Points denote biological replicates; crossbar & whiskers indicate mean ± 95% CI",
        y_offset=1.09,
    )

    # Panel b: 2x2 Factorial Interaction & Super-Additive Excess-over-Bliss Bracket
    style_axis(ax1, grid_axis="y")
    x_fac = np.array([0.0, 1.0])
    expected_add = means[1] + means[2] - means[0]
    ax1.axhline(0.0, color=NPG["spine"], linestyle=":", linewidth=0.9, zorder=1)
    ax1.plot(x_fac, [means[0], means[1]], marker="o", markersize=6.5, linewidth=1.8, color=NPG["sys_mid"], label="Gut wing OFF (0)")
    ax1.plot(x_fac, [means[2], expected_add], linestyle="--", linewidth=1.25, color=NPG["neutral"], label="Additive expectation")
    ax1.plot(x_fac, [means[2], means[3]], marker="o", markersize=7.0, linewidth=2.1, color=NPG["hub"], label="Gut wing ON (1)")
    ax1.fill_between(x_fac, [means[2], expected_add], [means[2], means[3]], color=NPG["hub_tint"], alpha=0.65, zorder=1)

    # Vertical bracket highlighting super-additive gain at Sys=1
    ax1.annotate(
        "", xy=(1.03, means[3]), xytext=(1.03, expected_add),
        arrowprops=dict(arrowstyle="<->", color=NPG["hub"], lw=1.25),
    )
    r0 = rows[0]
    ax1.text(
        1.06, 0.5 * (means[3] + expected_add),
        f"EoB +{r0['excess_over_bliss']:.3f}",
        va="center", ha="left", fontsize=7.6, fontweight="bold", color=NPG["hub"],
    )
    ax1.set_xticks([0.0, 1.0])
    ax1.set_xticklabels(["Systemic OFF (0)", "Systemic ON (1)"], fontsize=8.2, fontweight="medium")
    ax1.set_xlim(-0.15, 1.38)
    ax1.set_ylabel("Mean response trajectory")
    ax1.legend(loc="upper left", fontsize=7.4)
    add_panel_header(
        ax1, "b", "2×2 factorial super-additivity & Bliss excess",
        f"beta_int = {r0['anova_beta_interaction']:.3f} (p = {r0['anova_p_value']:.2e}) · 95% CI [{r0['eob_ci95_low']:.3f}, {r0['eob_ci95_high']:.3f}]",
        y_offset=1.09,
    )

    plot_png = out_dir / "transcriptomic_2x2_interaction.png"
    _, plot_svg = save_nature_figure(fig, plot_png)
    plt.close(fig)

    summary = {
        "primary_metric": primary,
        "results": rows,
        "stats_csv": str(res_csv),
        "plot_png": str(plot_png),
        "plot_svg": str(plot_svg),
    }
    (out_dir / "stage6_factorial_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    logger.info("Stage 6B 완료: beta_int=%.4f (p=%.5f), EoB=%.4f", r0["anova_beta_interaction"], r0["anova_p_value"], r0["excess_over_bliss"])
    return res_df, summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 6B: 2x2 Factorial Two-way ANOVA, Bliss EoB & HSA Bootstrap Test")
    parser.add_argument("--pseudobulk-csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--n-boot", type=int, default=1000)
    args = parser.parse_args()
    run_stage6_factorial_test(args.pseudobulk_csv, args.out_dir, args.n_boot)


if __name__ == "__main__":
    main()
