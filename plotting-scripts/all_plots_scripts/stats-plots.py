from __future__ import annotations
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import math
import os
from matplotlib.ticker import MultipleLocator
import matplotlib as mpl
import numpy as np
import pandas as pd
import pathlib

_HERE = pathlib.Path(__file__).resolve().parent

data_frames = {
    "1BJ1_xtal": pd.read_csv(_HERE / "data" / "1BJ1_xtal.csv"),
    "1DQJ_xtal": pd.read_csv(_HERE / "data" / "1DQJ_xtal.csv"),
    "3HFM_xtal": pd.read_csv(_HERE / "data" / "3HFM_xtal.csv"),
    "1BJ1_cofold": pd.read_csv(_HERE / "data" / "1BJ1_cofold.csv"),
    "1DQJ_cofold": pd.read_csv(_HERE / "data" / "1DQJ_cofold.csv"),
    "3HFM_cofold": pd.read_csv(_HERE / "data" / "3HFM_cofold.csv"),
}

def pearson_stat(x, y):
    return stats.pearsonr(x, y)[0]

def spearman_stat(x, y):
    return stats.spearmanr(x, y)[0]

def mae_stat(x, y):
    return np.mean(np.abs(x - y))

def ndcg(y_true, y_score):
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    
    order = np.argsort(y_score)[::-1]
    y_true_sorted = y_true[order]
    
    t_min, t_max = y_true_sorted.min(), y_true_sorted.max()
    if t_max - t_min > 0:
        rel = ((y_true_sorted - t_min) / (t_max - t_min)) * 10.0
    else:
        rel = np.zeros_like(y_true_sorted)

    gain = (2**rel) - 1
    discounts = np.log2(np.arange(len(gain)) + 2)
    
    dcg = np.sum(gain / discounts)
    ideal_gain = np.sort(gain)[::-1]
    idcg = np.sum(ideal_gain / discounts)
    
    return dcg / idcg if idcg > 0 else 0.0

def random_baseline_ndcg(y_true, y_score):
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    n = len(y_true)
    
    order = np.argsort(y_score)[::-1]
    y_true_sorted = y_true[order]
    
    t_min, t_max = y_true_sorted.min(), y_true_sorted.max()
    if t_max - t_min > 0:
        rel = ((y_true_sorted - t_min) / (t_max - t_min)) * 10.0
    else:
        rel = np.zeros_like(y_true_sorted)

    gain = (2**rel) - 1
    discounts = np.log2(np.arange(n) + 2)
    
    ideal_gain = np.sort(gain)[::-1]
    idcg = np.sum(ideal_gain / discounts)
    
    avg_gain = np.mean(gain)
    expected_random_dcg = avg_gain * np.sum(1.0 / discounts)
    expected_random_ndcg = expected_random_dcg / idcg if idcg > 0 else 0.0
        
    return float(expected_random_ndcg)



target_cent = "centered_exp_dG (kcal/mol)"
model_cent = "centered_calculated_dG (kcal/mol)"

boot_kwargs = {
    "n_resamples": 10000,
    "method": "BCa",
    "random_state": 42,
    "paired": True 
}

results = []


for key, df in data_frames.items():
    df_clean = df.dropna(subset=[target_cent, model_cent])
    
    
    x_c = df_clean[target_cent].to_numpy()
    y_c = df_clean[model_cent].to_numpy()
    data_c = (x_c, y_c)
    
    p_est = pearson_stat(x_c, y_c)
    p_boot = stats.bootstrap(data_c, pearson_stat, **boot_kwargs)
    
    s_est = spearman_stat(x_c, y_c)
    s_boot = stats.bootstrap(data_c, spearman_stat, **boot_kwargs)
    
    m_est = mae_stat(x_c, y_c)
    m_boot = stats.bootstrap(data_c, mae_stat, **boot_kwargs)
    
    ndcg_est = ndcg(-x_c, -y_c)
    ndcg_boot = stats.bootstrap((-x_c, -y_c), ndcg, **boot_kwargs)
    
    rndcg_est = random_baseline_ndcg(-x_c, -y_c)
    rndcg_boot = stats.bootstrap((-x_c, -y_c), random_baseline_ndcg, **boot_kwargs)
    
    results.append({
        "dataset": key,
        "pearson": p_est, "pearson_ci_lo": p_boot.confidence_interval.low, "pearson_ci_hi": p_boot.confidence_interval.high,
        "spearman": s_est, "spearman_ci_lo": s_boot.confidence_interval.low, "spearman_ci_hi": s_boot.confidence_interval.high,
        "mae": m_est, "mae_ci_lo": m_boot.confidence_interval.low, "mae_ci_hi": m_boot.confidence_interval.high,
        "ndcg": ndcg_est, "ndcg_ci_lo": ndcg_boot.confidence_interval.low, "ndcg_ci_hi": ndcg_boot.confidence_interval.high,
        "random_ndcg": rndcg_est, "random_ndcg_ci_lo": rndcg_boot.confidence_interval.low, "random_ndcg_ci_hi": rndcg_boot.confidence_interval.high
    })

stats_df = pd.DataFrame(results)


protein_names = ["1BJ1_xtal", "1DQJ_xtal", "3HFM_xtal", "1BJ1_cofold", "1DQJ_cofold", "3HFM_cofold"]
mpl.rcParams.update({
    'xtick.bottom': True, 'xtick.top': False,
    'ytick.left': True, 'ytick.right': False,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.grid': False
})



protein_names = ["1BJ1_xtal", "1DQJ_xtal", "3HFM_xtal", "1BJ1_cofold", "1DQJ_cofold", "3HFM_cofold"]
mpl.rcParams.update({
    'xtick.bottom': True, 'xtick.top': False,
    'ytick.left': True, 'ytick.right': False,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.grid': False
})



def make_panel(protein_names, outfile):
    grid_rows, grid_cols = 1, 3
    FACECOLOR, SCATTERCOLOR = 'white', '#2AA1BC'
    TEXTCOLOR, SPINECOLOR = 'black', 'black'
    IDEALCOLOR, SHADECOLOR = 'black', 'grey'
    FONTSIZE_AX_LABEL, FONTSIZE_TXTBOX = 32, 32
    FONTSIZE_TICKS, FONTSIZE_TITLE = 32, 32
    TICK_LEN, TICK_WIDTH = 16, 3.0
    MARKER_SIZE, LINE_WIDTH, SPINE_WIDTH, CAPSIZE = 10, 2.5, 3.0, 10
    # Initialize figure
    fig, axes = plt.subplots(grid_rows, grid_cols, figsize=(30, 10), dpi=800, facecolor=FACECOLOR)
    axes_flat = axes.flatten()

    for i, protein_name in enumerate(protein_names):
        ax = axes_flat[i]
        row, col = i // grid_cols, i % grid_cols
        
        if protein_name not in data_frames:
            ax.text(0.5, 0.5, f"Data missing:\n{protein_name}", ha='center', va='center', color='red', fontsize=FONTSIZE_TITLE)
            ax.axis('off')
            continue
        
        # Data Retrieval
        result = data_frames[protein_name]
        stats = stats_df[stats_df["dataset"]==protein_name]
        
        x = result["centered_exp_dG (kcal/mol)"].dropna()
        y = result['centered_calculated_dG (kcal/mol)'].loc[x.index].dropna()
        yerr = result['sem_calculated_DDG'].loc[x.index]
        
        # Statistics Text
        spearman_corr = float(stats["spearman"].iloc[0])
        ci_low, ci_high = float(stats["spearman_ci_lo"].iloc[0]), float(stats["spearman_ci_hi"].iloc[0])
        stat_text = rf"$\rho = {spearman_corr:.2f}$" + "\n" + rf"$(\text{{CI}}_{{95\%}}: [{ci_low:.2f}, {ci_high:.2f}])$"

        
        # Find max absolute value for symmetry, add x-% padding
        data_limit = max(abs(x.min()), abs(x.max()), abs(y.min()), abs(y.max()), 1)
        plot_limit = data_limit * 1.45 # padding to avoid text box collision
        # xseq spans the full plot area to ensure lines touch the edges
        xseq = np.linspace(-plot_limit*2, plot_limit*2, 100)

        #  Plotting Elements 
        # 1. Ideal line and Shading (Z-order 1-2)
        ax.plot(xseq, xseq, color=IDEALCOLOR, lw=LINE_WIDTH, alpha=0.4, linestyle="dotted", zorder=1)
        ax.fill_between(xseq, xseq - 1.0, xseq + 1.0, alpha=0.1, color=SHADECOLOR, zorder=1)

        # 2. Linear Regression (Fit)
        if len(x) > 1:
            coeffs = np.polyfit(x, y, deg=1)
            ax.plot(xseq, coeffs[0] * xseq + coeffs[1], color=SCATTERCOLOR, lw=LINE_WIDTH, zorder=2)

        # 3. Scatter Points (Z-order 3)
        ax.errorbar(x, y, yerr=yerr, fmt='o', color=SCATTERCOLOR, markersize=MARKER_SIZE, 
                    markeredgecolor='black', capsize=CAPSIZE, zorder=3)

        # Formatting
        ax.set_xlim(-plot_limit, plot_limit)
        ax.set_ylim(-plot_limit, plot_limit)
        ax.set_xmargin(0)
        ax.set_ymargin(0)
        ax.set_aspect('equal')
        
        # Move Text Box to Top Right to avoid centered data points
        ax.text(0.02, 0.98, stat_text, 
                fontsize=FONTSIZE_TXTBOX, 
                transform=ax.transAxes, 
                ha='left', 
                va='top', 
                color=TEXTCOLOR)

        # Labels and Ticks
        if row == grid_rows - 1:
            ax.set_xlabel("$ΔG_{exp}$ (kcal/mol)", fontsize=FONTSIZE_AX_LABEL)
        if col == 0:
            ax.set_ylabel("$ΔG_{pred}$ (kcal/mol)", fontsize=FONTSIZE_AX_LABEL)

        tick_val = math.ceil(plot_limit)
        major_ticks = np.linspace(-tick_val, tick_val, 5)
        major_ticks = np.unique(np.round(major_ticks)).astype(int)    
        ax.set_xticks(major_ticks)
        ax.set_yticks(major_ticks)
        ax.xaxis.set_minor_locator(MultipleLocator(1))
        ax.yaxis.set_minor_locator(MultipleLocator(1))
        
        ax.tick_params(axis='both', labelsize=FONTSIZE_TICKS, length=TICK_LEN, width=TICK_WIDTH)
        ax.tick_params(axis='both', which='minor', length=TICK_LEN/2, width=TICK_WIDTH/2)
        ax.set_facecolor(FACECOLOR)
        for spine in ax.spines.values():
            spine.set_linewidth(SPINE_WIDTH)
        ax.set_title(protein_name, fontsize=FONTSIZE_TITLE, pad=20, color=TEXTCOLOR)

    # Remove unused subplots
    for j in range(i + 1, len(axes_flat)):
        fig.delaxes(axes_flat[j])

    plt.subplots_adjust(wspace=0.3, top=0.9, bottom=0.15, left=0.1, right=0.95)
    plt.savefig(str(outfile), facecolor=FACECOLOR)
    plt.show()


xtal_names = ["1BJ1_xtal", "1DQJ_xtal", "3HFM_xtal"]
cofold_names = ["1BJ1_cofold", "1DQJ_cofold", "3HFM_cofold"]
make_panel(xtal_names, _HERE / "figures" / "FEP-xtal.pdf" )
make_panel(cofold_names, _HERE / "figures" / "FEP-cofold.pdf" )

# Difference wrappers (Model X - Model Y)
def spearman_diff(y_t, m_x, m_y): return spearman_stat(y_t, m_x) - spearman_stat(y_t, m_y)
def mae_diff(y_t, m_x, m_y): return mae_stat(y_t, m_x) - mae_stat(y_t, m_y)
def ndcg_diff(y_t, m_x, m_y): return ndcg(y_t, m_x) - ndcg(y_t, m_y)


systems = ["1BJ1", "1DQJ", "3HFM"]

boot_kwargs = {
    "n_resamples": 10000,
    "method": "BCa",
    "random_state": 42,
    "paired": True 
}

results = []

for sys in systems:
    # Fetch the two dataframes
    df_xtal = data_frames[f"{sys}_xtal"]
    df_cofold = data_frames[f"{sys}_cofold"]
    
    # Merge on mutation_key to guarantee the rows are strictly paired
    merged_df = pd.merge(
        df_xtal, 
        df_cofold, 
        on="mutation_key", 
        suffixes=("_xtal", "_cofold")
    )
    
    # Target is the experimental dG from xtal (which acts as ground truth)
    target_col = "centered_exp_dG (kcal/mol)_xtal"
    model_x_col = "centered_calculated_dG (kcal/mol)_xtal"
    model_y_col = "centered_calculated_dG (kcal/mol)_cofold"
    
    # Drop rows where any of the three required values are missing
    df_clean = merged_df.dropna(subset=[target_col, model_x_col, model_y_col])
    
    y_t = df_clean[target_col].to_numpy()
    m_x = df_clean[model_x_col].to_numpy()
    m_y = df_clean[model_y_col].to_numpy()
    
    # Calculate absolute evaluation errors
    err_xtal = np.abs(m_x - y_t)
    err_cofold = np.abs(m_y - y_t)
    
    # Perform the two-sided paired Wilcoxon signed-rank test
    w_stat, p_val = stats.wilcoxon(err_xtal, err_cofold, alternative='two-sided')
    
    # Triplets for bootstrap
    data_trip = (y_t, m_x, m_y)
    data_trip_neg = (-y_t, -m_x, -m_y)
    
    # Calculate Estimates & CIs

    s_est = spearman_diff(*data_trip)
    s_boot = stats.bootstrap(data_trip, spearman_diff, **boot_kwargs)
    
    m_est = mae_diff(*data_trip)
    m_boot = stats.bootstrap(data_trip, mae_diff, **boot_kwargs)
    
    ndcg_est = ndcg_diff(*data_trip_neg)
    ndcg_boot = stats.bootstrap(data_trip_neg, ndcg_diff, **boot_kwargs)
    
    # results
    results.append({
        "dataset": sys,
        "comparison": "xtal - cofold",
        "spearman_diff": s_est, "spearman_diff_ci_lo": s_boot.confidence_interval.low, "spearman_diff_ci_hi": s_boot.confidence_interval.high,
        "mae_diff": m_est, "mae_diff_ci_lo": m_boot.confidence_interval.low, "mae_diff_ci_hi": m_boot.confidence_interval.high,
        "ndcg_diff": ndcg_est, "ndcg_diff_ci_lo": ndcg_boot.confidence_interval.low, "ndcg_diff_ci_hi": ndcg_boot.confidence_interval.high,
        "wilcoxon_stat": w_stat, "wilcoxon_p_value": p_val # Inserted Wilcoxon results here
    })

pairwise_stats_df = pd.DataFrame(results)

clean_stats_df = stats_df.round(3)
clean_pairwise_df = pairwise_stats_df.round(3)

print("=== Individual Model Statistics ===")
print(clean_stats_df.to_markdown(index=False)) 

print("\n=== Pairwise Comparison Statistics ===")
print(clean_pairwise_df.to_markdown(index=False))