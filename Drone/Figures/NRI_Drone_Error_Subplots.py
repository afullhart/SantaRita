import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ====================================================================
# 1. FOLDER SETUP & DATA LOADING
# ====================================================================
base_dir = r'C:\Users\andre'
csv_path = r'C:\Users\andre\ScatterPlots\SRER_NRI_Plots_110m.csv'
csv_path_random = r'C:\Users\andre\ScatterPlots\SRER_NRI_Plots_110m_Random.csv'

os.makedirs(base_dir, exist_ok=True)

# Load the drone imagery results
df = pd.read_csv(csv_path)

# ====================================================================
# 2. BINNING & ERROR CALCULATION
# ====================================================================
# Create 5% bins for the Exact Bare Ground Percentage (0-100)
bins = np.arange(0, 105, 5)
df['BG_Bin'] = pd.cut(df['Exact_BGR_Pct'], bins=bins, include_lowest=True, right=False)

cover_scales = ['5cm', '25cm', '50cm', '100cm', '200cm']

# Calculate Errors (Sampled - Exact) for Bare Ground (mapping '5cm' display to '0cm' CSV column)
for scale in cover_scales:
    csv_scale = '0cm' if scale == '5cm' else scale
    df[f'BG_{scale}_Error'] = df[f'NRI_BGR_{csv_scale}_Pct'] - df['Exact_BGR_Pct']

# Calculate Errors for Herbaceous and Woody
for scale in cover_scales:
    csv_scale = '0cm' if scale == '5cm' else scale
    if f'NRI_Herb_{csv_scale}_Pct' in df.columns and 'Exact_Herb_Pct' in df.columns:
        df[f'Herb_{scale}_Error'] = df[f'NRI_Herb_{csv_scale}_Pct'] - df['Exact_Herb_Pct']
    if f'NRI_Woody_{csv_scale}_Pct' in df.columns and 'Exact_Woody_Pct' in df.columns:
        df[f'Woody_{scale}_Error'] = df[f'NRI_Woody_{csv_scale}_Pct'] - df['Exact_Woody_Pct']

# Calculate Errors for Fetch
fetch_scales = ['5cm', '25cm', '50cm', '100cm', '200cm']
for scale in fetch_scales:
    csv_scale = '0cm' if scale == '5cm' else scale
    df[f'Fetch_{scale}_Error'] = df[f'NRI_Fetch_{csv_scale}'] - df['Exact_Fetch_m']

# Calculate Errors for Canopy Gaps
gap_cols = ['Gap_0_24', 'Gap_25_50', 'Gap_51_100', 'Gap_101_200', 'Gap_gt_200']
for gap in gap_cols:
    df[f'{gap}_5cm_Error'] = df[f'NRI_{gap}'] - df[f'Exact_{gap}']

# ====================================================================
# 3. DATA AGGREGATION
# ====================================================================
def calc_mre(error_series, exact_series):
    valid = error_series.notna() & exact_series.notna() & (exact_series > 0)
    if not valid.any():
        return np.nan
    return (error_series[valid].abs() / exact_series[valid]).mean() * 100

results = []

# Group by the 5% bins and calculate metrics
for bin_val, group in df.groupby('BG_Bin', observed=False):
    # FILTER: Skip empty bins, but keep edge-cases with low sample sizes
    if group.empty:
        continue
    
    # Extract the sample size, true means, and exact geometric center of the bin
    d = {
        'True_BG_Mean': group['Exact_BGR_Pct'].mean(),
        'True_Fetch_Mean': group['Exact_Fetch_m'].mean(),
        'Sample_Size': len(group),
        'Bin_Center': bin_val.mid
    }
    
    if 'Exact_LPI_Pct' in group.columns:
        d['True_LPI_Mean'] = group['Exact_LPI_Pct'].mean()
    if 'Exact_Herb_Pct' in group.columns:
        d['True_Herb_Mean'] = group['Exact_Herb_Pct'].mean()
    if 'Exact_Woody_Pct' in group.columns:
        d['True_Woody_Mean'] = group['Exact_Woody_Pct'].mean()
        
    for gap in gap_cols:
        if f'Exact_{gap}' in group.columns:
            d[f'True_{gap}_Mean'] = group[f'Exact_{gap}'].mean()
    
    # Aggregate BG
    for scale in cover_scales:
        csv_scale = '0cm' if scale == '5cm' else scale
        d[f'BG_{scale}_Val'] = group[f'NRI_BGR_{csv_scale}_Pct'].mean()
        d[f'BG_{scale}_MAE'] = group[f'BG_{scale}_Error'].abs().mean()
        d[f'BG_{scale}_MRE'] = calc_mre(group[f'BG_{scale}_Error'], group['Exact_BGR_Pct'])
        d[f'BG_{scale}_Bias'] = group[f'BG_{scale}_Error'].mean()
        
    # Aggregate Herbaceous
    for scale in cover_scales:
        if f'Herb_{scale}_Error' in group.columns:
            csv_scale = '0cm' if scale == '5cm' else scale
            d[f'Herb_{scale}_Val'] = group[f'NRI_Herb_{csv_scale}_Pct'].mean()
            d[f'Herb_{scale}_MAE'] = group[f'Herb_{scale}_Error'].abs().mean()
            d[f'Herb_{scale}_MRE'] = calc_mre(group[f'Herb_{scale}_Error'], group['Exact_Herb_Pct'])
            d[f'Herb_{scale}_Bias'] = group[f'Herb_{scale}_Error'].mean()

    # Aggregate Woody
    for scale in cover_scales:
        if f'Woody_{scale}_Error' in group.columns:
            csv_scale = '0cm' if scale == '5cm' else scale
            d[f'Woody_{scale}_Val'] = group[f'NRI_Woody_{csv_scale}_Pct'].mean()
            d[f'Woody_{scale}_MAE'] = group[f'Woody_{scale}_Error'].abs().mean()
            d[f'Woody_{scale}_MRE'] = calc_mre(group[f'Woody_{scale}_Error'], group['Exact_Woody_Pct'])
            d[f'Woody_{scale}_Bias'] = group[f'Woody_{scale}_Error'].mean()
        
    # Aggregate Fetch
    for scale in fetch_scales:
        if f'Fetch_{scale}_Error' in group.columns:
            csv_scale = '0cm' if scale == '5cm' else scale
            d[f'Fetch_{scale}_Val'] = group[f'NRI_Fetch_{csv_scale}'].mean()
            d[f'Fetch_{scale}_MAE'] = group[f'Fetch_{scale}_Error'].abs().mean()
            d[f'Fetch_{scale}_MRE'] = calc_mre(group[f'Fetch_{scale}_Error'], group['Exact_Fetch_m'])
            d[f'Fetch_{scale}_Bias'] = group[f'Fetch_{scale}_Error'].mean()
        
    # Aggregate Gaps
    for gap in gap_cols:
        if f'{gap}_5cm_Error' in group.columns:
            d[f'{gap}_5cm_Val'] = group[f'NRI_{gap}'].mean()
            d[f'{gap}_5cm_MAE'] = group[f'{gap}_5cm_Error'].abs().mean()
            d[f'{gap}_5cm_MRE'] = calc_mre(group[f'{gap}_5cm_Error'], group[f'Exact_{gap}'])
            d[f'{gap}_5cm_Bias'] = group[f'{gap}_5cm_Error'].mean()
        
    results.append(d)

# Create final dataframe and drop any bins that ended up empty or NaN
mae_df = pd.DataFrame(results).dropna(subset=['True_BG_Mean']).sort_values('True_BG_Mean')

def aggregate_by_own_cover(df_in, prefix, exact_col, nri_prefix, scales, bin_edges):
    """Bins a cover metric by its own exact 5% cover intervals and aggregates Val, MAE, MRE, and Bias."""
    bin_series = pd.cut(df_in[exact_col], bins=bin_edges, include_lowest=True, right=False)
    rows = []
    for bin_val, group in df_in.groupby(bin_series, observed=False):
        if group.empty:
            continue
        d = {
            'True_Mean': group[exact_col].mean(),
            'Sample_Size': len(group),
            'Bin_Center': bin_val.mid
        }
        for scale in scales:
            csv_scale = '0cm' if scale == '5cm' else scale
            nri_col = f'{nri_prefix}_{csv_scale}_Pct'
            err_col = f'{prefix}_{scale}_Error'
            if nri_col in group.columns and err_col in group.columns:
                d[f'{prefix}_{scale}_Val'] = group[nri_col].mean()
                d[f'{prefix}_{scale}_MAE'] = group[err_col].abs().mean()
                d[f'{prefix}_{scale}_MRE'] = calc_mre(group[err_col], group[exact_col])
                d[f'{prefix}_{scale}_Bias'] = group[err_col].mean()
        rows.append(d)
    return pd.DataFrame(rows).dropna(subset=['True_Mean']).sort_values('True_Mean')

def aggregate_by_own_cover_random(df_in, exact_col, pt_prefix, pt_counts, bin_edges):
    """Bins a random-point cover metric by its own exact 5% cover intervals and aggregates Val, MAE, MRE, and Bias."""
    bin_series = pd.cut(df_in[exact_col], bins=bin_edges, include_lowest=True, right=False)
    rows = []
    for bin_val, group in df_in.groupby(bin_series, observed=False):
        if group.empty:
            continue
        d = {
            'True_Mean': group[exact_col].mean(),
            'Sample_Size': len(group),
            'Bin_Center': bin_val.mid
        }
        for pt in pt_counts:
            val_col = f'{pt_prefix}_{pt}'
            if val_col in group.columns:
                err_series = group[val_col] - group[exact_col]
                d[f'pt_{pt}_Val'] = group[val_col].mean()
                d[f'pt_{pt}_MAE'] = err_series.abs().mean()
                d[f'pt_{pt}_MRE'] = calc_mre(err_series, group[exact_col])
                d[f'pt_{pt}_Bias'] = err_series.mean()
        rows.append(d)
    return pd.DataFrame(rows).dropna(subset=['True_Mean']).sort_values('True_Mean')

# ====================================================================
# 4. HELPER: ROBUST Y-AXIS AUTOSCALING
# ====================================================================
def autoscale_y_robust(ax, margin=0.05, force_zero=False):
    """Autoscales the y-axis tightly based on the actual lines plotted on the axes."""
    min_y = np.inf
    max_y = -np.inf
    has_data = False
    
    # Extract data directly from the plotted matplotlib lines to avoid indexing issues
    for line in ax.lines:
        y_data = line.get_ydata()
        valid_y = y_data[np.isfinite(y_data)]
        if len(valid_y) > 0:
            min_y = min(min_y, valid_y.min())
            max_y = max(max_y, valid_y.max())
            has_data = True
            
    if has_data:
        if force_zero:
            # Ensure 0 is included within the data limits bounds
            min_y = min(min_y, 0)
            max_y = max(max_y, 0)
            
        y_range = max_y - min_y
        if y_range == 0:
            y_range = 1.0 # fallback if a line is completely flat
            
        ax.set_ylim(min_y - (y_range * margin), max_y + (y_range * margin))

# ====================================================================
# 5. GLOBAL PLOTTING CONFIGURATION
# ====================================================================
scale_colors = {
    '5cm': 'black',
    '25cm': 'forestgreen',
    '50cm': 'dodgerblue',
    '100cm': 'darkorange',
    '200cm': 'crimson'
}

# ====================================================================
# PLOTTING - FIGURE 1: Original 4x9 Configuration
# ====================================================================
plot_config_1 = [
    ('BG', 'Total Bare Ground (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Fetch', 'Mean Fetch (m)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Gap_0_24', 'Canopy Gap 0-24cm (%)', ['5cm'], 'steelblue'),
    ('Gap_25_50', 'Canopy Gap 25-50cm (%)', ['5cm'], 'cadetblue'),
    ('Gap_51_100', 'Canopy Gap 51-100cm (%)', ['5cm'], 'mediumseagreen'),
    ('Gap_101_200', 'Canopy Gap 101-200cm (%)', ['5cm'], 'darkorange'),
    ('Gap_gt_200', 'Canopy Gap >200cm (%)', ['5cm'], 'firebrick'),
    ('Herb', 'Herbaceous Cover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Woody', 'Woody Cover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None)
]

fig1, axes1 = plt.subplots(4, 9, figsize=(36, 16), constrained_layout=True)
fig1.suptitle("Drone Imagery Metrics (Values, MAE, MRE, Bias) Across Bare Ground Gradient", fontsize=20, weight='bold')

for col, (prefix, title, scales, col_color) in enumerate(plot_config_1):
    ax_val = axes1[0, col]
    ax_mae = axes1[1, col]
    ax_mre = axes1[2, col]
    ax_bias = axes1[3, col]
    
    # Plot Exact Reference Lines on the Value Row
    if prefix == 'BG':
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_BG_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix == 'Fetch':
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_Fetch_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix.startswith('Gap'):
        ax_val.plot(mae_df['True_BG_Mean'], mae_df[f'True_{prefix}_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix == 'Herb' and 'True_Herb_Mean' in mae_df.columns:
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_Herb_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix == 'Woody' and 'True_Woody_Mean' in mae_df.columns:
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_Woody_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
        
    for scale in scales:
        var_base = f'{prefix}_{scale}'
        if f'{var_base}_Val' not in mae_df.columns:
            continue
            
        color = scale_colors[scale] if len(scales) > 1 else col_color
        label_name = f'{scale} Point' if scale != '5cm' else '5cm Point'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 7}
        
        ax_val.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Val'], label=label_name, **line_kws)
        ax_mae.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_MAE'], **line_kws)
        ax_mre.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_MRE'], **line_kws)
        ax_bias.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Bias'], **line_kws)
        
    autoscale_y_robust(ax_val, force_zero=False)
    autoscale_y_robust(ax_mae, force_zero=False)
    autoscale_y_robust(ax_mre, force_zero=False)
    autoscale_y_robust(ax_bias, force_zero=True) 
        
    ax_val.set_title(title, fontsize=15, pad=12)
    ax_val.axvline(50, color='gray', linestyle=':', linewidth=2)
    ax_val.set_xlim(0, 100)
    ax_val.set_xticks(np.arange(0, 81, 20))  
    ax_val.grid(True, alpha=0.3)
    ax_val.legend(loc='upper right', fontsize=10)
    
    if col == 0: 
        ax_val.set_ylabel("Sampled Value", fontsize=13)
        
        # Add a secondary axis for the sample size bar chart using exact bin intervals
        ax_twin = ax_val.twinx()
        ax_twin.bar(mae_df['Bin_Center'], mae_df['Sample_Size'], width=4.5, color='gray', alpha=0.25, zorder=0)
        ax_twin.set_ylim(0, 75) # Scale y-axis up to 75 so the max bars stretch closer to the legend
        ax_twin.set_yticks([10, 20, 30, 40])
        # Place ticks inside to prevent layout collision; push labels slightly inside too
        ax_twin.tick_params(axis='y', direction='in', pad=-15, labelsize=9)
        for label in ax_twin.get_yticklabels():
            label.set_horizontalalignment('right')
            
        ax_twin.set_ylabel("Bin Sample Size", fontsize=10, rotation=270, labelpad=15)
            
        # Ensure bars stay behind the main plot lines
        ax_val.set_zorder(ax_twin.get_zorder() + 1)
        ax_val.patch.set_visible(False)
    
    ax_mae.axvline(50, color='gray', linestyle=':', linewidth=2)
    ax_mae.set_xlim(0, 100)
    ax_mae.set_xticks(np.arange(0, 81, 20))  
    ax_mae.grid(True, alpha=0.3)
    if col == 0: ax_mae.set_ylabel("Mean Absolute Error", fontsize=13)
        
    ax_mre.axvline(50, color='gray', linestyle=':', linewidth=2)
    ax_mre.set_xlim(0, 100)
    ax_mre.set_xticks(np.arange(0, 81, 20))  
    ax_mre.grid(True, alpha=0.3)
    if col == 0: ax_mre.set_ylabel("Mean Relative Error (%)", fontsize=13)
        
    ax_bias.axvline(50, color='gray', linestyle=':', linewidth=2)
    ax_bias.axhline(0, color='gray', linestyle='--', linewidth=1.5)
    ax_bias.set_xlim(0, 100)  
    ax_bias.set_xticks(np.arange(0, 81, 20))
    ax_bias.grid(True, alpha=0.3)
    ax_bias.set_xlabel("True Bare Ground (%)", fontsize=12)
    if col == 0: ax_bias.set_ylabel("Mean Bias", fontsize=13)

# ====================================================================
# PLOTTING - FIGURE 2: UNIQUE 2x5 DRONE VALUES GRID
# ====================================================================
plot_config_2 = [
    ('BG', 'Total Bare\nGround (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Herb', 'Herbaceous\nCover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Woody', 'Woody\nCover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Fetch', 'Mean\nFetch (m)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('LPI', 'Largest Patch\nIndex (%)', [], 'black'), 
    ('Gap_0_24', 'Canopy Gap\n0-24 cm (%)', ['5cm'], 'steelblue'),
    ('Gap_25_50', 'Canopy Gap\n25-50 cm (%)', ['5cm'], 'cadetblue'),
    ('Gap_51_100', 'Canopy Gap\n51-100 cm (%)', ['5cm'], 'mediumseagreen'),
    ('Gap_101_200', 'Canopy Gap\n101-200 cm (%)', ['5cm'], 'darkorange'),
    ('Gap_gt_200', 'Canopy Gap\n+200 cm (%)', ['5cm'], 'firebrick')
]

plt.rcParams.update({
    'figure.constrained_layout.use': True,
    'figure.constrained_layout.w_pad': 0.02,
    'figure.constrained_layout.h_pad': 0.02,
    'figure.constrained_layout.wspace': 0.02,
    'figure.constrained_layout.hspace': 0.02,
})

fig2, axes2 = plt.subplots(2, 5, figsize=(11, 5))
fig2.suptitle("Drone Imagery Metrics vs True Bare Ground (%)", fontsize=17, weight='bold', y=1.05)

for idx, (prefix, title, scales, col_color) in enumerate(plot_config_2):
    row = idx // 5
    col = idx % 5
    ax = axes2[row, col]
    
    letter = chr(ord('a') + idx)
    
    if prefix == 'BG': true_col = 'True_BG_Mean'
    elif prefix == 'Fetch': true_col = 'True_Fetch_Mean'
    elif prefix == 'LPI': true_col = 'True_LPI_Mean'
    elif prefix == 'Herb': true_col = 'True_Herb_Mean'
    elif prefix == 'Woody': true_col = 'True_Woody_Mean'
    elif prefix.startswith('Gap'): true_col = f'True_{prefix}_Mean'

    if true_col in mae_df.columns:
        linestyle = '-' if prefix == 'LPI' else '--'
        linecolor = 'black' if prefix == 'LPI' else 'gray'
        ax.plot(mae_df['True_BG_Mean'], mae_df[true_col], color=linecolor, linestyle=linestyle, linewidth=2, label='Exact Value', zorder=1)
        
    for scale in scales:
        var_base = f'{prefix}_{scale}'
        if f'{var_base}_Val' not in mae_df.columns:
            continue
            
        color = scale_colors[scale] if len(scales) > 1 else col_color
        label = f'{scale}' if scale != '5cm' else '5cm'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 6}
        
        ax.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Val'], label=label, **line_kws)
        
    autoscale_y_robust(ax, force_zero=False)
        
    title_str = r"$\mathbf{" + letter + r".}$ " + title
    ax.set_title(title_str, fontsize=14, pad=8) 
    ax.axvline(50, color='gray', linestyle=':', linewidth=2)
    ax.set_xlim(0, 100)
    ax.set_xticks(np.arange(0, 81, 20)) 
    
    ax.tick_params(axis='both', which='major', labelsize=7.5) 
    ax.grid(True, alpha=0.3)
    
    if ax.get_legend_handles_labels()[0]:
        ax.legend(loc='upper right', fontsize=7.5, handlelength=1.0, borderpad=0.2, labelspacing=0.1, handletextpad=0.4, framealpha=0.7) 
            
    if row == 1:
        if col == 2:
            ax.set_xlabel("True Bare Ground (%)", fontsize=14, weight='bold') 
        else:
            ax.set_xlabel("")

fig2.supylabel("Fraction % (or, m for Mean Fetch)", fontsize=14, weight='bold')

# ====================================================================
# PLOTTING - FIGURE 3: COVER METRICS (BG, HERB, WOODY) ACROSS BGR
# ====================================================================
plt.rcdefaults() # Reset rcParams to avoid constrained_layout squishing from Figure 2

fig3_config = [
    ('BG', 'Total Bare Ground (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Herb', 'Herbaceous Cover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Woody', 'Woody Cover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None)
]

fig3, axes3 = plt.subplots(3, 4, figsize=(16, 12), constrained_layout=True)
fig3.suptitle("  Drone Imagery Cover Metrics Across Bare Ground Gradient", fontsize=20, weight='bold')

for row, (prefix, title, scales, col_color) in enumerate(fig3_config):
    ax_val = axes3[row, 0]
    ax_mae = axes3[row, 1]
    ax_mre = axes3[row, 2]
    ax_bias = axes3[row, 3]

    if prefix == 'BG':
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_BG_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix == 'Herb' and 'True_Herb_Mean' in mae_df.columns:
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_Herb_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix == 'Woody' and 'True_Woody_Mean' in mae_df.columns:
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_Woody_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)

    for scale in scales:
        var_base = f'{prefix}_{scale}'
        if f'{var_base}_Val' not in mae_df.columns:
            continue
            
        color = scale_colors[scale] if len(scales) > 1 else col_color
        label_name = f'{scale} Point' if scale != '5cm' else '5cm Point'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 7}
        
        ax_val.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Val'], label=label_name, **line_kws)
        ax_mae.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_MAE'], **line_kws)
        ax_mre.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_MRE'], **line_kws)
        ax_bias.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Bias'], **line_kws)

    autoscale_y_robust(ax_val, force_zero=False)
    autoscale_y_robust(ax_mae, force_zero=False)
    autoscale_y_robust(ax_mre, force_zero=False)
    autoscale_y_robust(ax_bias, force_zero=True) 

    for ax in [ax_val, ax_mae, ax_mre, ax_bias]:
        ax.set_xlim(0, 100)
        ax.set_xticks(np.arange(0, 81, 20)) 
        ax.axvline(50, color='gray', linestyle=':', linewidth=2)
        
    ax_val.set_ylabel(title, fontsize=13, weight='bold') 
    ax_val.grid(True, alpha=0.3)
    
    if row == 0:
        ax_val.legend(loc='upper right', fontsize=10)
        
        # Add a secondary axis for the sample size bar chart using exact bin intervals
        ax_twin = ax_val.twinx()
        ax_twin.bar(mae_df['Bin_Center'], mae_df['Sample_Size'], width=4.5, color='gray', alpha=0.25, zorder=0)
        ax_twin.set_ylim(0, 75) # Scale y-axis up to 75 so the max bars stretch closer to the legend
        ax_twin.set_yticks([10, 20, 30, 40])
        # Place ticks inside to prevent layout collision; push labels slightly inside too
        ax_twin.tick_params(axis='y', direction='in', pad=-15, labelsize=9)
        for label in ax_twin.get_yticklabels():
            label.set_horizontalalignment('right')
            
        ax_twin.set_ylabel("Bin Sample Size", fontsize=10, rotation=270, labelpad=15)
            
        # Ensure bars stay behind the main plot lines
        ax_val.set_zorder(ax_twin.get_zorder() + 1)
        ax_val.patch.set_visible(False)

    ax_mae.grid(True, alpha=0.3)
    ax_mre.grid(True, alpha=0.3)

    ax_bias.axhline(0, color='gray', linestyle='--', linewidth=1.5)
    ax_bias.grid(True, alpha=0.3)

    if row == 0:
        ax_val.set_title("Sampled Value", fontsize=15, pad=12)
        ax_mae.set_title("Mean Absolute Error", fontsize=15, pad=12)
        ax_mre.set_title("Mean Relative Error (%)", fontsize=15, pad=12)
        ax_bias.set_title("Mean Bias", fontsize=15, pad=12)

    if row == 2:
        for ax in [ax_val, ax_mae, ax_mre, ax_bias]:
            ax.set_xlabel("True Bare Ground (%)", fontsize=13, weight='bold')

# ====================================================================
# PLOTTING - FIGURE 4: SPATIAL METRICS (FETCH, GAPS)
# ====================================================================
fig4_config = [
    ('Fetch', 'Mean Fetch (m)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Gap_0_24', 'Canopy Gap\n0-24cm (%)', ['5cm'], 'steelblue'),
    ('Gap_25_50', 'Canopy Gap\n25-50cm (%)', ['5cm'], 'cadetblue'),
    ('Gap_51_100', 'Canopy Gap\n51-100cm (%)', ['5cm'], 'mediumseagreen'),
    ('Gap_101_200', 'Canopy Gap\n101-200cm (%)', ['5cm'], 'darkorange'),
    ('Gap_gt_200', 'Canopy Gap\n>200cm (%)', ['5cm'], 'firebrick')
]

fig4, axes4 = plt.subplots(6, 4, figsize=(16, 24), constrained_layout=True)
fig4.suptitle("Drone Imagery Spatial Structure Metrics Across Bare Ground Gradient", fontsize=24, weight='bold')

for row, (prefix, title, scales, col_color) in enumerate(fig4_config):
    ax_val = axes4[row, 0]
    ax_mae = axes4[row, 1]
    ax_mre = axes4[row, 2]
    ax_bias = axes4[row, 3]

    if prefix == 'Fetch':
        ax_val.plot(mae_df['True_BG_Mean'], mae_df['True_Fetch_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)
    elif prefix.startswith('Gap'):
        ax_val.plot(mae_df['True_BG_Mean'], mae_df[f'True_{prefix}_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)

    for scale in scales:
        var_base = f'{prefix}_{scale}'
        if f'{var_base}_Val' not in mae_df.columns:
            continue
            
        color = scale_colors[scale] if len(scales) > 1 else col_color
        label_name = f'{scale} Point' if scale != '5cm' else '5cm Point'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 7}
        
        ax_val.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Val'], label=label_name, **line_kws)
        ax_mae.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_MAE'], **line_kws)
        ax_mre.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_MRE'], **line_kws)
        ax_bias.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Bias'], **line_kws)

    autoscale_y_robust(ax_val, force_zero=False)
    autoscale_y_robust(ax_mae, force_zero=False)
    autoscale_y_robust(ax_mre, force_zero=False)
    autoscale_y_robust(ax_bias, force_zero=True) 

    for ax in [ax_val, ax_mae, ax_mre, ax_bias]:
        ax.set_xlim(0, 100)
        ax.set_xticks(np.arange(0, 81, 20)) 
        ax.axvline(50, color='gray', linestyle=':', linewidth=2)
        ax.tick_params(axis='both', labelsize=12)
        
    ax_val.set_ylabel(title, fontsize=16, weight='bold') 
    ax_val.grid(True, alpha=0.3)
    
    # Place legend in upper left so it clears the secondary y-axis ticks
    ax_val.legend(loc='upper left', fontsize=10, framealpha=0.4)

    # Secondary axis for the BGR bin sample size histogram (matching Figure 6)
    ax_twin = ax_val.twinx()
    ax_twin.bar(mae_df['Bin_Center'], mae_df['Sample_Size'], width=4.5, color='gray', alpha=0.25, zorder=0)
    max_n = mae_df['Sample_Size'].max()
    top_lim = max(75, int(np.ceil(max_n * 1.35 / 10) * 10))
    ytick_max = max(40, int(np.ceil(max_n / 10) * 10))
    ax_twin.set_ylim(0, top_lim)
    ax_twin.set_yticks(np.arange(10, ytick_max + 1, 10))
    ax_twin.tick_params(axis='y', direction='in', pad=-18, labelsize=10)
    for label in ax_twin.get_yticklabels():
        label.set_horizontalalignment('right')

    ax_twin.set_ylabel("Bin Sample Size", fontsize=12, rotation=270, labelpad=16)

    # Ensure bars stay behind the main plot lines
    ax_val.set_zorder(ax_twin.get_zorder() + 1)
    ax_val.patch.set_visible(False)

    ax_mae.grid(True, alpha=0.3)
    ax_mre.grid(True, alpha=0.3)

    ax_bias.axhline(0, color='gray', linestyle='--', linewidth=1.5)
    ax_bias.grid(True, alpha=0.3)

    if row == 0:
        ax_val.set_title("Sampled Value", fontsize=16, weight='bold', pad=12)
        ax_mae.set_title("Mean Absolute Error", fontsize=16, weight='bold', pad=12)
        ax_mre.set_title("Mean Relative Error (%)", fontsize=16, weight='bold', pad=12)
        ax_bias.set_title("Mean Bias", fontsize=16, weight='bold', pad=12)

    if row == 5:
        for ax in [ax_val, ax_mae, ax_mre, ax_bias]:
            ax.set_xlabel("True Bare Ground (%)", fontsize=16, weight='bold')

# ====================================================================
# PLOTTING - FIGURE 5: 9-PANEL DRONE VALUES GRID (NO LPI: 4 TOP CENTERED / 5 BOTTOM)
# ====================================================================
plot_config_5 = [
    ('BG', 'Total Bare\nGround (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Herb', 'Herbaceous\nCover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Woody', 'Woody\nCover (%)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Fetch', 'Mean\nFetch (m)', ['5cm', '25cm', '50cm', '100cm', '200cm'], None),
    ('Gap_0_24', 'Canopy Gap\n0-24 cm (%)', ['5cm'], 'steelblue'),
    ('Gap_25_50', 'Canopy Gap\n25-50 cm (%)', ['5cm'], 'cadetblue'),
    ('Gap_51_100', 'Canopy Gap\n51-100 cm (%)', ['5cm'], 'mediumseagreen'),
    ('Gap_101_200', 'Canopy Gap\n101-200 cm (%)', ['5cm'], 'darkorange'),
    ('Gap_gt_200', 'Canopy Gap\n+200 cm (%)', ['5cm'], 'firebrick')
]

fig5 = plt.figure(figsize=(11, 5.2))
# 2x10 GridSpec: each subplot spans 2 columns so top row (4 plots) centers cleanly over bottom row (5 plots)
gs5 = fig5.add_gridspec(2, 10, left=0.075, right=0.99, bottom=0.12, top=0.83, wspace=0.55, hspace=0.52)

fig5.suptitle("Drone Imagery Metrics vs True Bare Ground (%)", fontsize=17, weight='bold', y=0.98)

for idx, (prefix, title, scales, col_color) in enumerate(plot_config_5):
    if idx < 4:
        # Top row: 4 centered subplots (columns 1:3, 3:5, 5:7, 7:9)
        ax = fig5.add_subplot(gs5[0, 1 + 2 * idx : 3 + 2 * idx])
    else:
        # Bottom row: 5 full-width subplots (columns 0:2, 2:4, 4:6, 6:8, 8:10)
        bot_col = idx - 4
        ax = fig5.add_subplot(gs5[1, 2 * bot_col : 2 * bot_col + 2])

    letter = chr(ord('a') + idx)

    if prefix == 'BG': true_col = 'True_BG_Mean'
    elif prefix == 'Fetch': true_col = 'True_Fetch_Mean'
    elif prefix == 'Herb': true_col = 'True_Herb_Mean'
    elif prefix == 'Woody': true_col = 'True_Woody_Mean'
    elif prefix.startswith('Gap'): true_col = f'True_{prefix}_Mean'

    if true_col in mae_df.columns:
        ax.plot(mae_df['True_BG_Mean'], mae_df[true_col], color='gray', linestyle='--', linewidth=2, label='Exact Value', zorder=1)

    for scale in scales:
        var_base = f'{prefix}_{scale}'
        if f'{var_base}_Val' not in mae_df.columns:
            continue

        color = scale_colors[scale] if len(scales) > 1 else col_color
        label = f'{scale}' if scale != '5cm' else '5cm'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 6}

        ax.plot(mae_df['True_BG_Mean'], mae_df[f'{var_base}_Val'], label=label, **line_kws)

    autoscale_y_robust(ax, force_zero=False)

    title_str = r"$\mathbf{" + letter + r".}$ " + title
    ax.set_title(title_str, fontsize=14, pad=8)
    ax.axvline(50, color='gray', linestyle=':', linewidth=2)
    ax.set_xlim(0, 100)
    ax.set_xticks(np.arange(0, 81, 20))

    ax.tick_params(axis='both', which='major', labelsize=7.5)
    ax.grid(True, alpha=0.3)

    if ax.get_legend_handles_labels()[0]:
        ax.legend(loc='upper right', fontsize=7.5, handlelength=1.0, borderpad=0.2, labelspacing=0.1, handletextpad=0.4, framealpha=0.7)

    # Center the shared x-axis label under the middle bottom-row subplot (idx == 6)
    if idx == 6:
        ax.set_xlabel("True Bare Ground (%)", fontsize=14, weight='bold')
    else:
        ax.set_xlabel("")

fig5.supylabel("Sampled Value (% or m for MF)", fontsize=14, weight='bold', x=0.015)

# ====================================================================
# PLOTTING - FIGURE 6: COVER METRICS ACROSS RESPECTIVE COVER GRADIENTS
# ====================================================================
fig6_config = [
    ('BG',    'Exact_BGR_Pct',   'NRI_BGR',   'Total Bare Ground (%)', 'True Bare Ground (%)',       cover_scales),
    ('Herb',  'Exact_Herb_Pct',  'NRI_Herb',  'Herbaceous Cover (%)',  'True Herbaceous Cover (%)',  cover_scales),
    ('Woody', 'Exact_Woody_Pct', 'NRI_Woody', 'Woody Cover (%)',       'True Woody Cover (%)',       cover_scales)
]

fig6, axes6 = plt.subplots(3, 4, figsize=(16, 13), constrained_layout=True)
fig6.suptitle("  Drone Imagery Cover Metrics Across Respective Cover Gradients", fontsize=20, weight='bold')

for row, (prefix, exact_col, nri_prefix, y_title, x_label, scales) in enumerate(fig6_config):
    ax_val = axes6[row, 0]
    ax_mae = axes6[row, 1]
    ax_mre = axes6[row, 2]
    ax_bias = axes6[row, 3]

    if exact_col not in df.columns:
        continue

    sub_df = aggregate_by_own_cover(df, prefix, exact_col, nri_prefix, scales, bins)

    # 1:1 Exact Reference Line for each metric's own cover gradient
    ax_val.plot(sub_df['True_Mean'], sub_df['True_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)

    for scale in scales:
        var_base = f'{prefix}_{scale}'
        if f'{var_base}_Val' not in sub_df.columns:
            continue

        color = scale_colors[scale]
        label_name = f'{scale} Point' if scale != '5cm' else '5cm Point'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 7}

        ax_val.plot(sub_df['True_Mean'], sub_df[f'{var_base}_Val'], label=label_name, **line_kws)
        ax_mae.plot(sub_df['True_Mean'], sub_df[f'{var_base}_MAE'], **line_kws)
        ax_mre.plot(sub_df['True_Mean'], sub_df[f'{var_base}_MRE'], **line_kws)
        ax_bias.plot(sub_df['True_Mean'], sub_df[f'{var_base}_Bias'], **line_kws)

    autoscale_y_robust(ax_val, force_zero=False)
    autoscale_y_robust(ax_mae, force_zero=False)
    autoscale_y_robust(ax_mre, force_zero=False)
    autoscale_y_robust(ax_bias, force_zero=True)

    for ax in [ax_val, ax_mae, ax_mre, ax_bias]:
        ax.set_xlim(0, 100)
        ax.set_xticks(np.arange(0, 81, 20))
        ax.axvline(50, color='gray', linestyle=':', linewidth=2)
        ax.set_xlabel(x_label, fontsize=13, weight='bold')

    ax_val.set_ylabel(y_title, fontsize=13, weight='bold')
    ax_val.grid(True, alpha=0.3)

    if row == 0:
        ax_val.legend(loc='upper right', fontsize=10)

    # Secondary axis for each cover metric's own bin sample size histogram
    ax_twin = ax_val.twinx()
    ax_twin.bar(sub_df['Bin_Center'], sub_df['Sample_Size'], width=4.5, color='gray', alpha=0.25, zorder=0)
    max_n = sub_df['Sample_Size'].max()
    top_lim = max(75, int(np.ceil(max_n * 1.35 / 10) * 10))
    ytick_max = max(40, int(np.ceil(max_n / 10) * 10))
    ax_twin.set_ylim(0, top_lim)
    ax_twin.set_yticks(np.arange(10, ytick_max + 1, 10))
    ax_twin.tick_params(axis='y', direction='in', pad=-15, labelsize=9)
    for label in ax_twin.get_yticklabels():
        label.set_horizontalalignment('right')

    ax_twin.set_ylabel("Bin Sample Size", fontsize=10, rotation=270, labelpad=15)

    # Ensure bars stay behind the main plot lines
    ax_val.set_zorder(ax_twin.get_zorder() + 1)
    ax_val.patch.set_visible(False)

    ax_mae.grid(True, alpha=0.3)
    ax_mre.grid(True, alpha=0.3)

    ax_bias.axhline(0, color='gray', linestyle='--', linewidth=1.5)
    ax_bias.grid(True, alpha=0.3)

    if row == 0:
        ax_val.set_title("Sampled Value", fontsize=13, weight='bold', pad=12)
        ax_mae.set_title("Mean Absolute Error", fontsize=13, weight='bold', pad=12)
        ax_mre.set_title("Mean Relative Error (%)", fontsize=13, weight='bold', pad=12)
        ax_bias.set_title("Mean Bias", fontsize=13, weight='bold', pad=12)

# ====================================================================
# PLOTTING - FIGURE 7: COVER METRICS ACROSS RESPECTIVE GRADIENTS (RANDOM POINTS)
# ====================================================================
df_rand = pd.read_csv(csv_path_random)
available_rand_pts = sorted([int(c.split('_')[-1]) for c in df_rand.columns if c.startswith('BGR_pt_')])
print(f"Available point counts in SRER_NRI_Plots_110m_Random.csv: {available_rand_pts}")

# Match each Fig 6 transect interval's exact point total (150 m total transect length)
# to the closest available random-point column using N^(-0.5) sampling-error distance
# (picks exact match if present; resolves ties to the column closest in binomial error: [5000, 700, 300, 200, 70])
target_interval_pts = [
    ('5cm',   3000),
    ('25cm',  600),
    ('50cm',  300),
    ('100cm', 150),
    ('200cm', 75),
]
plot_rand_pts = []
rand_pt_colors = {}
for interval_lbl, target_n in target_interval_pts:
    closest_pt = min(available_rand_pts, key=lambda p: abs(p ** -0.5 - target_n ** -0.5))
    print(f"  Fig 7 match: {interval_lbl} ({target_n} pts) -> {closest_pt} Points")
    if closest_pt not in plot_rand_pts:
        plot_rand_pts.append(closest_pt)
        rand_pt_colors[closest_pt] = scale_colors[interval_lbl]

fig7_config = [
    ('BGR_Exact',       'BGR_pt',       'Total Bare Ground (%)', 'True Bare Ground (%)'),
    ('Herb_Pct_Exact',  'Herb_Pct_pt',  'Herbaceous Cover (%)',  'True Herbaceous Cover (%)'),
    ('Woody_Pct_Exact', 'Woody_Pct_pt', 'Woody Cover (%)',       'True Woody Cover (%)')
]

fig7, axes7 = plt.subplots(3, 4, figsize=(16, 13), constrained_layout=True)
fig7.suptitle("  Drone Imagery Cover Metrics Across Respective Cover Gradients (Random Points)", fontsize=20, weight='bold')

for row, (exact_col, pt_prefix, y_title, x_label) in enumerate(fig7_config):
    ax_val = axes7[row, 0]
    ax_mae = axes7[row, 1]
    ax_mre = axes7[row, 2]
    ax_bias = axes7[row, 3]

    if exact_col not in df_rand.columns:
        continue

    sub_df = aggregate_by_own_cover_random(df_rand, exact_col, pt_prefix, plot_rand_pts, bins)

    # 1:1 Exact Reference Line for each metric's own cover gradient
    ax_val.plot(sub_df['True_Mean'], sub_df['True_Mean'], color='gray', linestyle='--', linewidth=2, label='Exact True Value', zorder=1)

    for pt in plot_rand_pts:
        if f'pt_{pt}_Val' not in sub_df.columns:
            continue

        color = rand_pt_colors[pt]
        label_name = f'{pt} Points'
        line_kws = {'marker': 'o', 'color': color, 'linestyle': '-', 'linewidth': 2.5, 'markersize': 7}

        ax_val.plot(sub_df['True_Mean'], sub_df[f'pt_{pt}_Val'], label=label_name, **line_kws)
        ax_mae.plot(sub_df['True_Mean'], sub_df[f'pt_{pt}_MAE'], **line_kws)
        ax_mre.plot(sub_df['True_Mean'], sub_df[f'pt_{pt}_MRE'], **line_kws)
        ax_bias.plot(sub_df['True_Mean'], sub_df[f'pt_{pt}_Bias'], **line_kws)

    autoscale_y_robust(ax_val, force_zero=False)
    autoscale_y_robust(ax_mae, force_zero=False)
    autoscale_y_robust(ax_mre, force_zero=False)
    autoscale_y_robust(ax_bias, force_zero=True)

    for ax in [ax_val, ax_mae, ax_mre, ax_bias]:
        ax.set_xlim(0, 100)
        ax.set_xticks(np.arange(0, 81, 20))
        ax.axvline(50, color='gray', linestyle=':', linewidth=2)
        ax.set_xlabel(x_label, fontsize=13, weight='bold')

    ax_val.set_ylabel(y_title, fontsize=13, weight='bold')
    ax_val.grid(True, alpha=0.3)

    if row == 0:
        ax_val.legend(loc='upper right', fontsize=10)

    # Secondary axis for each cover metric's own bin sample size histogram
    ax_twin = ax_val.twinx()
    ax_twin.bar(sub_df['Bin_Center'], sub_df['Sample_Size'], width=4.5, color='gray', alpha=0.25, zorder=0)
    max_n = sub_df['Sample_Size'].max()
    top_lim = max(75, int(np.ceil(max_n * 1.35 / 10) * 10))
    ytick_max = max(40, int(np.ceil(max_n / 10) * 10))
    tick_step = 10 if ytick_max <= 60 else (20 if ytick_max <= 120 else max(50, int(np.ceil(ytick_max / 5 / 10) * 10)))
    ax_twin.set_ylim(0, top_lim)
    ax_twin.set_yticks(np.arange(tick_step, ytick_max + 1, tick_step))
    ax_twin.tick_params(axis='y', direction='in', pad=-15, labelsize=9)
    for label in ax_twin.get_yticklabels():
        label.set_horizontalalignment('right')

    ax_twin.set_ylabel("Bin Sample Size", fontsize=10, rotation=270, labelpad=15)

    # Ensure bars stay behind the main plot lines
    ax_val.set_zorder(ax_twin.get_zorder() + 1)
    ax_val.patch.set_visible(False)

    ax_mae.grid(True, alpha=0.3)
    ax_mre.grid(True, alpha=0.3)

    ax_bias.axhline(0, color='gray', linestyle='--', linewidth=1.5)
    ax_bias.grid(True, alpha=0.3)

    if row == 0:
        ax_val.set_title("Sampled Value", fontsize=13, weight='bold', pad=12)
        ax_mae.set_title("Mean Absolute Error", fontsize=13, weight='bold', pad=12)
        ax_mre.set_title("Mean Relative Error (%)", fontsize=13, weight='bold', pad=12)
        ax_bias.set_title("Mean Bias", fontsize=13, weight='bold', pad=12)

# ====================================================================
# 6. EXPORT
# ====================================================================
img_path1 = os.path.join(base_dir, 'Drone_Metrics_MultiScale.svg')
img_path2 = os.path.join(base_dir, 'Drone_Metrics_Values_2x5.svg')
img_path3 = os.path.join(base_dir, 'Drone_Cover_Metrics.svg')
img_path4 = os.path.join(base_dir, 'Drone_Spatial_Metrics.svg')
img_path5 = os.path.join(base_dir, 'Drone_Metrics_Values_NoLPI.svg')
img_path6 = os.path.join(base_dir, 'Drone_Cover_Metrics_RespectiveGradients.svg')
img_path7 = os.path.join(base_dir, 'Drone_Cover_Metrics_RespectiveGradients_Random.svg')

fig1.savefig(img_path1, format='svg', dpi=300, bbox_inches='tight')
fig2.savefig(img_path2, format='svg', dpi=300, bbox_inches='tight')
fig3.savefig(img_path3, format='svg', dpi=300, bbox_inches='tight')
fig4.savefig(img_path4, format='svg', dpi=300, bbox_inches='tight')
fig5.savefig(img_path5, format='svg', dpi=300, bbox_inches='tight')
fig6.savefig(img_path6, format='svg', dpi=300, bbox_inches='tight')
fig7.savefig(img_path7, format='svg', dpi=300, bbox_inches='tight')

print("All figures successfully saved as SVG.")
plt.show()
