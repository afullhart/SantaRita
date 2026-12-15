import pandas as pd
import numpy as np
import scipy.stats as stats
import matplotlib.pyplot as plt
import seaborn as sns
import warnings

# Suppress runtime warnings for division by zero (handled intentionally with NaNs)
warnings.filterwarnings('ignore', category=RuntimeWarning)

# ====================================================================
# GLOBAL PLOT SETTINGS
# ====================================================================
# Boosted base font size for colorbars and ticks to ensure readability
plt.rcParams.update({'font.size': 16}) 

# ====================================================================
# 1. LOAD DATA & DEFINE MAPPINGS
# ====================================================================
df = pd.read_csv(r"C:\Users\andre\ScatterPlots\SRER_NRI_Plots_110m.csv")

# Metrics dictionary with abbreviated names, 'cm' removed from CGF labels
metrics_info = {
    'BGR': {'exact': 'Exact_BGR_Pct', 'nri_pattern': 'NRI_BGR_{scale}_Pct'},
    'HP': {'exact': 'Exact_Herb_Pct', 'nri_pattern': 'NRI_Herb_{scale}_Pct'},
    'WP': {'exact': 'Exact_Woody_Pct', 'nri_pattern': 'NRI_Woody_{scale}_Pct'},
    'MF': {'exact': 'Exact_Fetch_m', 'nri_pattern': 'NRI_Fetch_{scale}'},
    'CGF 0-24': {'exact': 'Exact_Gap_0_24', 'nri_pattern': 'NRI_Gap_0_24', 'is_gap': True},
    'CGF 25-50': {'exact': 'Exact_Gap_25_50', 'nri_pattern': 'NRI_Gap_25_50', 'is_gap': True},
    'CGF 51-100': {'exact': 'Exact_Gap_51_100', 'nri_pattern': 'NRI_Gap_51_100', 'is_gap': True},
    'CGF 101-200': {'exact': 'Exact_Gap_101_200', 'nri_pattern': 'NRI_Gap_101_200', 'is_gap': True},
    'CGF +200': {'exact': 'Exact_Gap_gt_200', 'nri_pattern': 'NRI_Gap_gt_200', 'is_gap': True},
}

scales = ['5cm', '25cm', '50cm', '100cm', '200cm']
results = []

# ====================================================================
# 2. NON-PARAMETRIC BOOTSTRAP FUNCTION (WITH FIXED SEED)
# ====================================================================
def compute_pi_width(X, Y, n_boot=2000, alpha=0.05, seed=42):
    """Calculates the mean width of non-parametric prediction intervals deterministically."""
    rng = np.random.default_rng(seed)
    n = len(X)
    pi_preds = np.zeros((n_boot, n))

    for i in range(n_boot):
        # Pairs Bootstrapping using generator
        indices = rng.choice(n, size=n, replace=True)
        x_boot = X[indices]
        y_boot = Y[indices]

        # Fit Bootstrap Model using Theil-Sen Estimator
        if np.std(x_boot) == 0:
            slope, intercept = 0, np.median(y_boot)
        else:
            res = stats.mstats.theilslopes(y_boot, x_boot)
            slope, intercept = res[0], res[1]

        # Calculate Empirical Residuals
        residuals = y_boot - (slope * x_boot + intercept)

        # Predict over the ORIGINAL X values
        y_hat = slope * X + intercept

        # Add Resampled Residuals
        noise = rng.choice(residuals, size=n, replace=True)
        pi_preds[i, :] = y_hat + noise

    # Extract Percentiles for the Bounds
    lower_pct = (alpha / 2) * 100
    upper_pct = (1 - alpha / 2) * 100

    pi_lo = np.percentile(pi_preds, lower_pct, axis=0)
    pi_up = np.percentile(pi_preds, upper_pct, axis=0)

    # Return the Mean PI Width
    return np.mean(pi_up - pi_lo)


# ====================================================================
# 3. CALCULATE METRICS IN A SINGLE PASS
# ====================================================================
def calculate_stats(scl, x_vals, y_vals):
    """Calculates Pearson r, Spearman rho, Sen's Slope (with Sig), PBIAS, MAE, MRE, and MPIW"""
    if len(x_vals) > 1:
        # Correlations
        r, _ = stats.pearsonr(x_vals, y_vals)
        rho, _ = stats.spearmanr(x_vals, y_vals)
        
        # Regression & Errors
        sens, _, _, _ = stats.theilslopes(y_vals, x_vals)
        mae = np.mean(np.abs(y_vals - x_vals))
        mre = np.nanmean(np.abs(y_vals - x_vals) / np.where(x_vals == 0, np.nan, np.abs(x_vals))) * 100
        
        # Percent Bias
        sum_x = np.sum(x_vals)
        pbias = (np.sum(y_vals - x_vals) / sum_x) * 100 if sum_x != 0 else np.nan
        
        # Mean Prediction Interval Width (Bootstrapped with seed=42 for reproducibility)
        mpiw = compute_pi_width(x_vals.values, y_vals.values, n_boot=2000, seed=42)
        
        # Significance of Sen's Slope != 1 (1-Tailed Mann-Kendall)
        y_trans = y_vals - x_vals
        tau, p_val_2tail = stats.kendalltau(x_vals, y_trans)
        if not pd.isna(tau):
            if sens > 1:
                p_1tail = p_val_2tail / 2 if tau > 0 else 1.0
            elif sens < 1:
                p_1tail = p_val_2tail / 2 if tau < 0 else 1.0
            else:
                p_1tail = 1.0
            is_sig = p_1tail < 0.05
        else:
            is_sig = False
            
        return {
            'Metric': metric, 'Scale': scl, 
            'r': r, 'rho': rho, 
            'Sens_Slope': sens, 'Sig_Slope': is_sig, 
            'PBIAS': pbias, 'MAE': mae, 'MRE': mre, 'MPIW': mpiw
        }
    return None

print("Calculating metrics and non-parametric prediction intervals. This may take a moment...")

for metric, info in metrics_info.items():
    exact_col = info['exact']
    
    if info.get('is_gap'):
        # Gaps use only the 5cm baseline (stored without scale suffix in CSV)
        nri_col = info['nri_pattern']
        if exact_col in df.columns and nri_col in df.columns:
            valid_idx = df[exact_col].notna() & df[nri_col].notna()
            x = df.loc[valid_idx, exact_col]
            y = df.loc[valid_idx, nri_col]
            
            res = calculate_stats('5cm', x, y)
            if res: results.append(res)
    else:
        # Check across all specified scales (5cm, 25cm, 50cm, etc.)
        for scale in scales:
            # Map the '5cm' display scale to the CSV's '0cm' column naming convention
            csv_scale_tag = '0cm' if scale == '5cm' else scale
            nri_col = info['nri_pattern'].format(scale=csv_scale_tag)
                
            if exact_col in df.columns and nri_col in df.columns:
                valid_idx = df[exact_col].notna() & df[nri_col].notna()
                x = df.loc[valid_idx, exact_col]
                y = df.loc[valid_idx, nri_col]
                
                res = calculate_stats(scale, x, y)
                if res: results.append(res)

res_df = pd.DataFrame(results)

# ====================================================================
# 4. PIVOT & REORDER DATA
# ====================================================================
r_pivot = res_df.pivot(index='Metric', columns='Scale', values='r')
rho_pivot = res_df.pivot(index='Metric', columns='Scale', values='rho')
sens_pivot = res_df.pivot(index='Metric', columns='Scale', values='Sens_Slope')
sig_pivot = res_df.pivot(index='Metric', columns='Scale', values='Sig_Slope')
pbias_pivot = res_df.pivot(index='Metric', columns='Scale', values='PBIAS')
mae_pivot = res_df.pivot(index='Metric', columns='Scale', values='MAE')
mre_pivot = res_df.pivot(index='Metric', columns='Scale', values='MRE')
mpiw_pivot = res_df.pivot(index='Metric', columns='Scale', values='MPIW')

# Applied ordering from top-to-bottom with original labels
metric_order = ['BGR', 'HP', 'WP', 'MF', 'CGF 0-24', 'CGF 25-50', 'CGF 51-100', 'CGF 101-200', 'CGF +200']
scale_order = ['5cm', '25cm', '50cm', '100cm', '200cm']

# Safe reindexing to maintain desired visual plotting order
pivots = [r_pivot, rho_pivot, sens_pivot, sig_pivot, pbias_pivot, mae_pivot, mre_pivot, mpiw_pivot]
for i in range(len(pivots)):
    pivots[i] = pivots[i].reindex(index=[m for m in metric_order if m in pivots[i].index], columns=scale_order)
r_pivot, rho_pivot, sens_pivot, sig_pivot, pbias_pivot, mae_pivot, mre_pivot, mpiw_pivot = pivots

# ====================================================================
# 5. HELPERS FOR HEATMAP VISUALS
# ====================================================================
def add_strikes(ax, data_pivot):
    """Draws a diagonal strike through cells that contain NaN values."""
    for i in range(data_pivot.shape[0]):
        for j in range(data_pivot.shape[1]):
            if pd.isna(data_pivot.iloc[i, j]):
                # Draw a diagonal line from bottom-left to top-right of the cell
                ax.plot([j, j+1], [i+1, i], color='gray', lw=2.0)

def create_custom_annot(data_pivot):
    """Generates custom annotations, formatting 'MF' to 3 decimals and others to 2."""
    annot = np.empty_like(data_pivot.values, dtype=object)
    for i in range(data_pivot.shape[0]):
        metric = data_pivot.index[i]
        for j in range(data_pivot.shape[1]):
            val = data_pivot.iloc[i, j]
            if pd.isna(val):
                annot[i, j] = ""
            else:
                # Apply 3 decimal places specifically for Mean Fetch (MF)
                annot[i, j] = f"{val:.3f}" if metric == 'MF' else f"{val:.2f}"
    return annot

def create_2dec_annot(data_pivot):
    """Generates custom annotations, formatting 'MF' to 2 decimals. """
    annot = np.empty_like(data_pivot.values, dtype=object)
    for i in range(data_pivot.shape[0]):
        metric = data_pivot.index[i]
        for j in range(data_pivot.shape[1]):
            val = data_pivot.iloc[i, j]
            if pd.isna(val):
                annot[i, j] = ""
            else:
                annot[i, j] = f"{val:.2f}"
    return annot

# Create custom string annotations for Sen's Slope to append asterisks
sens_annot = np.empty_like(sens_pivot.values, dtype=object)
for i in range(sens_pivot.shape[0]):
    for j in range(sens_pivot.shape[1]):
        val = sens_pivot.iloc[i, j]
        is_sig = sig_pivot.iloc[i, j]
        if pd.isna(val):
            sens_annot[i, j] = ""
        else:
            sens_annot[i, j] = f"{val:.2f}*" if is_sig else f"{val:.2f}"


# ====================================================================
# 6. PLOTTING - FIGURE 1: Pearson r, Spearman rho, & Sen's Slope
# ====================================================================
fig1, axes1 = plt.subplots(1, 3, figsize=(22, 8))

# Left Plot: Pearson r
sns.heatmap(r_pivot, annot=True, fmt=".2f", cmap="Blues", ax=axes1[0], 
            annot_kws={"size": 18}, cbar_kws={'label': 'Pearson $r$'}, mask=r_pivot.isnull()) 
add_strikes(axes1[0], r_pivot)  
axes1[0].annotate('a.\n', xy=(0, 1), xytext=(-80, 20), xycoords='axes fraction', textcoords='offset points', fontsize=24, fontweight='bold', ha='right', va='bottom')
axes1[0].set_title('Pearson Correlation ($r$)\nExact vs Sampled', loc='center', fontsize=22, fontweight='normal', pad=20)
axes1[0].set_ylabel('') 
axes1[0].set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
axes1[0].tick_params(axis='both', which='major', labelsize=16)

# Middle Plot: Spearman rho
sns.heatmap(rho_pivot, annot=True, fmt=".2f", cmap="Blues", ax=axes1[1], 
            annot_kws={"size": 18}, cbar_kws={'label': r'Spearman $\rho$'}, mask=rho_pivot.isnull()) 
add_strikes(axes1[1], rho_pivot)  
axes1[1].annotate('b.\n', xy=(0, 1), xytext=(-80, 20), xycoords='axes fraction', textcoords='offset points', fontsize=24, fontweight='bold', ha='right', va='bottom')
axes1[1].set_title(r'Spearman Rank Correlation ($\rho$)' + '\nExact vs Sampled', loc='center', fontsize=22, fontweight='normal', pad=20)
axes1[1].set_ylabel('')
axes1[1].set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
axes1[1].tick_params(axis='both', which='major', labelsize=16)

# Right Plot: Sen's Slope (with Significance Asterisks)
sns.heatmap(sens_pivot, annot=sens_annot, fmt="", cmap="vlag", center=1.0, ax=axes1[2], 
            annot_kws={"size": 18}, cbar_kws={'label': "Sen's Slope"}, mask=sens_pivot.isnull()) 
add_strikes(axes1[2], sens_pivot)  
axes1[2].annotate('c.\n', xy=(0, 1), xytext=(-80, 20), xycoords='axes fraction', textcoords='offset points', fontsize=24, fontweight='bold', ha='right', va='bottom')
axes1[2].set_title("Sen's Slope\nExact vs Sampled (* Sig < 1 or > 1)", loc='center', fontsize=22, fontweight='normal', pad=20)
axes1[2].set_ylabel('')
axes1[2].set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
axes1[2].tick_params(axis='both', which='major', labelsize=16)

plt.tight_layout(w_pad=1.0)
plt.savefig(r'C:\Users\andre\ScatterPlots\Exact_vs_Sampled_Heatmaps.svg', format='svg', dpi=300, bbox_inches='tight')
plt.show()


# ====================================================================
# 7. PLOTTING - FIGURE 2: PBIAS, MAE, & MRE
# ====================================================================
pbias_annot = create_2dec_annot(pbias_pivot)
mae_annot = create_custom_annot(mae_pivot)
mre_annot = create_2dec_annot(mre_pivot)

fig2, axes2 = plt.subplots(1, 3, figsize=(22, 8))

# Left Plot: Percent Bias (PBIAS)
sns.heatmap(pbias_pivot, annot=pbias_annot, fmt="", cmap="vlag", center=0, ax=axes2[0], 
            annot_kws={"size": 18}, cbar_kws={'label': 'Percent Bias (%)'}, mask=pbias_pivot.isnull()) 
add_strikes(axes2[0], pbias_pivot)  
axes2[0].annotate('a.\n', xy=(0, 1), xytext=(-80, 20), xycoords='axes fraction', textcoords='offset points', fontsize=24, fontweight='bold', ha='right', va='bottom')
axes2[0].set_title('Percent Bias (PBIAS)\nExact vs Sampled (%)', loc='center', fontsize=22, fontweight='normal', pad=20)
axes2[0].set_ylabel('') 
axes2[0].set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
axes2[0].tick_params(axis='both', which='major', labelsize=16)

# Middle Plot: Mean Absolute Error (MAE)
sns.heatmap(mae_pivot, annot=mae_annot, fmt="", cmap="Reds", ax=axes2[1], 
            annot_kws={"size": 18}, cbar_kws={'label': 'Mean Absolute Error'}, mask=mae_pivot.isnull()) 
add_strikes(axes2[1], mae_pivot)  
axes2[1].annotate('b.\n', xy=(0, 1), xytext=(-80, 20), xycoords='axes fraction', textcoords='offset points', fontsize=24, fontweight='bold', ha='right', va='bottom')
axes2[1].set_title('Mean Absolute Error (MAE)\nExact vs Sampled', loc='center', fontsize=22, fontweight='normal', pad=20)
axes2[1].set_ylabel('')
axes2[1].set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
axes2[1].tick_params(axis='both', which='major', labelsize=16)

# Right Plot: Mean Relative Error (MRE)
sns.heatmap(mre_pivot, annot=mre_annot, fmt="", cmap="Oranges", ax=axes2[2], 
            annot_kws={"size": 18}, cbar_kws={'label': "Mean Relative Error (%)"}, mask=mre_pivot.isnull()) 
add_strikes(axes2[2], mre_pivot)  
axes2[2].annotate('c.\n', xy=(0, 1), xytext=(-80, 20), xycoords='axes fraction', textcoords='offset points', fontsize=24, fontweight='bold', ha='right', va='bottom')
axes2[2].set_title("Mean Relative Error (MRE)\nExact vs Sampled (% of Exact)", loc='center', fontsize=22, fontweight='normal', pad=20)
axes2[2].set_ylabel('')
axes2[2].set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
axes2[2].tick_params(axis='both', which='major', labelsize=16)

plt.tight_layout(w_pad=1.0)
plt.savefig(r'C:\Users\andre\ScatterPlots\Error_Metrics_Heatmaps.svg', format='svg', dpi=300, bbox_inches='tight')
plt.show()


# ====================================================================
# 8. PLOTTING - FIGURE 3: Mean Prediction Interval Width (MPIW)
# ====================================================================
mpiw_annot = create_custom_annot(mpiw_pivot)

fig3, ax3 = plt.subplots(figsize=(8.5, 8))

sns.heatmap(mpiw_pivot, annot=mpiw_annot, fmt="", cmap="Purples", ax=ax3, 
            annot_kws={"size": 18}, cbar_kws={'label': 'Mean PI Width'}, mask=mpiw_pivot.isnull()) 
add_strikes(ax3, mpiw_pivot)  
ax3.set_title("Mean 95% Prediction Interval Width\nExact vs Sampled", pad=20, fontsize=22, fontweight='bold')
ax3.set_ylabel('Indicator', fontsize=18, fontweight='bold')
ax3.set_xlabel('Transect Sampling Scale', fontsize=18, fontweight='bold')
ax3.tick_params(axis='both', which='major', labelsize=16)

plt.tight_layout()
plt.savefig(r'C:\Users\andre\ScatterPlots\Mean_PI_Width_Heatmap.svg', format='svg', dpi=300, bbox_inches='tight')
plt.show()

print("Processing complete. Heatmaps saved to C:\\Users\\andre\\ScatterPlots\\")


# ====================================================================
# 9. COMBINED TWO-STACKED 3-METRIC SUMMARY TABLE (FIGURES 4, 5 [NO MRE], & 6)
# ====================================================================
r_annot = create_2dec_annot(r_pivot)
rho_annot = create_2dec_annot(rho_pivot)

def build_formatted_subtable(annot_array, ref_pivot, na_str='–'):
    """Converts a formatted annotation array into a DataFrame matching ref_pivot."""
    sub_df = pd.DataFrame(annot_array, index=ref_pivot.index, columns=ref_pivot.columns)
    sub_df.index = [idx.replace('-', '–') for idx in sub_df.index]      # En-dash for CGF ranges
    sub_df.columns = [c.replace('cm', '') for c in sub_df.columns]      # Compact interval headers: 5, 25, 50, 100, 200
    return sub_df.replace("", na_str)

# Top block: Error & Precision (3 metrics column-wise)
panel_a_dict = {
    'Mean 95% PI Width': build_formatted_subtable(mpiw_annot, mpiw_pivot),
    'Percent Bias (PBIAS, %)': build_formatted_subtable(pbias_annot, pbias_pivot),
    'Mean Absolute Error (MAE)': build_formatted_subtable(mae_annot, mae_pivot),
}
panel_a_df = pd.concat(panel_a_dict, axis=1, names=['Error & Precision', 'Sampling Interval (cm)'])
panel_a_df.index.name = None

# Bottom block: Correlation & Slope (3 metrics column-wise)
panel_b_dict = {
    'Pearson Correlation (r)': build_formatted_subtable(r_annot, r_pivot),
    'Spearman Rank Correlation (ρ)': build_formatted_subtable(rho_annot, rho_pivot),
    "Sen's Slope (* p < 0.05 vs. 1:1)": build_formatted_subtable(sens_annot, sens_pivot),
}
panel_b_df = pd.concat(panel_b_dict, axis=1, names=['Correlation & Slope', 'Sampling Interval (cm)'])
panel_b_df.index.name = None

# Print both stacked blocks in console without truncation
with pd.option_context('display.max_rows', None, 'display.max_columns', None, 'display.width', 180):
    print("\nError & Precision:")
    print(panel_a_df)
    print("\nCorrelation & Slope:")
    print(panel_b_df)

# Export stacked blocks to a single Excel sheet (preserves text formatting & merged headers)
try:
    xlsx_table_path = r'C:\Users\andre\ScatterPlots\Combined_Error_Summary_Table.xlsx'
    with pd.ExcelWriter(xlsx_table_path, engine='openpyxl') as writer:
        panel_a_df.to_excel(writer, sheet_name='Summary_Table', startrow=0)
        panel_b_df.to_excel(writer, sheet_name='Summary_Table', startrow=len(panel_a_df) + 4)
    print(f"\nStacked Excel summary table saved to {xlsx_table_path}")
except ImportError:
    print("Note: Install 'openpyxl' (pip install openpyxl) to export the .xlsx file.")

# Export directly to a formatted single-page Landscape Word table with standard 1.0" margins (requires python-docx)
try:
    from docx import Document
    from docx.shared import Inches, Pt, RGBColor
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
    from docx.enum.section import WD_ORIENT
    from docx.oxml import OxmlElement, parse_xml
    from docx.oxml.ns import nsdecls, qn

    def _set_shading(cell, fill_hex):
        cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>'))

    def _set_margins(cell, top=28, bottom=28, left=30, right=30):
        tcMar = OxmlElement('w:tcMar')
        for m, val in [('top', top), ('bottom', bottom), ('left', left), ('right', right)]:
            node = OxmlElement(f'w:{m}')
            node.set(qn('w:w'), str(val))
            node.set(qn('w:type'), 'dxa')
            tcMar.append(node)
        cell._tc.get_or_add_tcPr().append(tcMar)

    def _set_borders(cell, top=None, bottom=None, left=None, right=None):
        tcPr = cell._tc.get_or_add_tcPr()
        tcBorders = tcPr.first_child_found_in("w:tcBorders")
        if tcBorders is None:
            tcBorders = OxmlElement('w:tcBorders')
            tcPr.append(tcBorders)
        for edge, spec in [('top', top), ('bottom', bottom), ('left', left), ('right', right)]:
            if spec is not None:
                el = tcBorders.find(qn(f'w:{edge}')) or OxmlElement(f'w:{edge}')
                if el.getparent() is None:
                    tcBorders.append(el)
                el.set(qn('w:val'), spec.get('val', 'single'))
                el.set(qn('w:sz'), str(spec.get('sz', 4)))
                el.set(qn('w:space'), '0')
                el.set(qn('w:color'), spec.get('color', '000000'))

    def _set_row_cant_split(row):
        row._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))

    def _fmt_cell(cell, text, bold=False, italic=False, size=8, align=WD_ALIGN_PARAGRAPH.CENTER, color=RGBColor(0x1F, 0x29, 0x37)):
        cell.text = ''
        p = cell.paragraphs[0]
        p.alignment = align
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.0
        run = p.add_run(str(text))
        run.font.name = 'Calibri'
        run.font.size = Pt(size)
        run.bold = bold
        run.italic = italic
        run.font.color.rgb = color
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    doc = Document()
    sec = doc.sections[0]
    sec.orientation = WD_ORIENT.LANDSCAPE
    sec.page_width, sec.page_height = Inches(11.0), Inches(8.5)
    sec.left_margin = sec.right_margin = Inches(1.0)
    sec.top_margin = sec.bottom_margin = Inches(1.0)

    # Table caption
    caption = doc.add_paragraph()
    caption.paragraph_format.space_before = Pt(0)
    caption.paragraph_format.space_after = Pt(5)
    caption.paragraph_format.line_spacing = 1.08
    r_bold = caption.add_run('Table 1. ')
    r_bold.bold = True
    r_bold.font.name = 'Calibri'
    r_bold.font.size = Pt(9.5)
    r_bold.font.color.rgb = RGBColor(0x11, 0x18, 0x27)
    r_body = caption.add_run(
        'Paired estimation error, precision, and correlation statistics comparing exhaustive plot-wide UAS benchmarks '
        'against virtual three-spoke radial transect estimates across sampling intervals for 110 m circular plots (n = 202).'
    )
    r_body.font.name = 'Calibri'
    r_body.font.size = Pt(9.5)
    r_body.font.color.rgb = RGBColor(0x1F, 0x29, 0x37)

    n_ind = len(panel_a_df.index)
    tbl = doc.add_table(rows=(n_ind + 2) * 2, cols=16)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    tbl._tbl.tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}><w:top w:val="none"/><w:left w:val="none"/><w:bottom w:val="none"/>'
        '<w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/></w:tblBorders>'
    ))
    tbl._tbl.tblPr.append(parse_xml(f'<w:tblLayout {nsdecls("w")} w:type="fixed"/>'))
    tbl._tbl.tblPr.append(parse_xml(f'<w:tblW {nsdecls("w")} w:w="{int(9.0 * 1440)}" w:type="dxa"/>'))

    # 1.35 + 15 * 0.51 = 9.00 in (fits standard 1.0" margins on US Letter Landscape)
    col_widths = [Inches(1.35)] + [Inches(0.51)] * 15
    for gc, w in zip(tbl._tbl.tblGrid.findall(qn('w:gridCol')), col_widths):
        gc.set(qn('w:w'), str(int(round(w.inches * 1440))))

    B_HEAVY = {'val': 'single', 'sz': 12, 'color': '1F2937'}
    B_MED   = {'val': 'single', 'sz': 6,  'color': '4B5563'}
    B_LIGHT = {'val': 'single', 'sz': 4,  'color': 'D1D5DB'}
    B_GROUP = {'val': 'single', 'sz': 4,  'color': 'CBD5E1'}
    B_NONE  = {'val': 'none',   'sz': 0,  'color': 'FFFFFF'}

    for p_idx, (p_label, p_dict) in enumerate([('Error & Precision', panel_a_dict), ('Correlation & Slope', panel_b_dict)]):
        start_r = p_idx * (n_ind + 2)
        r_top, r_sub = tbl.rows[start_r], tbl.rows[start_r + 1]
        _set_row_cant_split(r_top)
        _set_row_cant_split(r_sub)
        for ci, w in enumerate(col_widths):
            r_top.cells[ci].width = r_sub.cells[ci].width = w

        _set_shading(r_top.cells[0], 'E5E9F0')
        _set_shading(r_sub.cells[0], 'F3F5F8')
        _set_margins(r_top.cells[0], 42, 32, 45, 30)
        _set_margins(r_sub.cells[0], 28, 36, 45, 30)
        _fmt_cell(r_top.cells[0], p_label, bold=True, size=8.5, align=WD_ALIGN_PARAGRAPH.LEFT, color=RGBColor(0x11, 0x18, 0x27))
        _fmt_cell(r_sub.cells[0], 'Sampling Interval (cm)', bold=True, italic=True, size=8, align=WD_ALIGN_PARAGRAPH.LEFT, color=RGBColor(0x37, 0x41, 0x51))
        _set_borders(r_top.cells[0], top=B_HEAVY, bottom=B_LIGHT, right=B_GROUP)
        _set_borders(r_sub.cells[0], bottom=B_MED, right=B_GROUP)

        for gi, (m_name, sub_df) in enumerate(p_dict.items()):
            cs = 1 + gi * 5
            merged = r_top.cells[cs].merge(r_top.cells[cs + 4])
            merged.width = Inches(0.51 * 5)
            _set_shading(merged, 'E5E9F0')
            _set_margins(merged, 42, 32, 20, 20)
            _fmt_cell(merged, m_name, bold=True, size=8.5, color=RGBColor(0x11, 0x18, 0x27))
            _set_borders(merged, top=B_HEAVY, bottom=B_LIGHT, left=B_GROUP, right=(B_GROUP if gi < 2 else B_NONE))

            for ii, iv in enumerate(sub_df.columns):
                cell = r_sub.cells[cs + ii]
                _set_shading(cell, 'F3F5F8')
                _set_margins(cell, 28, 36, 15, 15)
                _fmt_cell(cell, iv, bold=True, size=8, color=RGBColor(0x37, 0x41, 0x51))
                _set_borders(cell, bottom=B_MED, left=(B_GROUP if ii == 0 else B_NONE), right=(B_GROUP if ii == 4 and gi < 2 else B_NONE))

        for di, ind in enumerate(panel_a_df.index):
            row = tbl.rows[start_r + 2 + di]
            _set_row_cant_split(row)
            is_last = (di == n_ind - 1)
            row_bot = B_HEAVY if (is_last and p_idx == 1) else (B_LIGHT if di == 3 else B_NONE)
            zebra = (di % 2 == 1)

            c0 = row.cells[0]
            c0.width = col_widths[0]
            if zebra: _set_shading(c0, 'F9FAFB')
            _set_margins(c0, 24, 42 if is_last else 24, 45, 30)
            _fmt_cell(c0, ind, bold=True, size=8, align=WD_ALIGN_PARAGRAPH.LEFT, color=RGBColor(0x11, 0x18, 0x27))
            _set_borders(c0, bottom=row_bot, right=B_GROUP)

            for gi, (_, sub_df) in enumerate(p_dict.items()):
                for ii, val in enumerate(sub_df.loc[ind].values):
                    cell = row.cells[1 + gi * 5 + ii]
                    cell.width = col_widths[1 + gi * 5 + ii]
                    if zebra: _set_shading(cell, 'F9FAFB')
                    _set_margins(cell, 24, 42 if is_last else 24, 15, 15)
                    txt_col = RGBColor(0x9C, 0xA3, 0xAF) if val == '–' else RGBColor(0x1F, 0x29, 0x37)
                    _fmt_cell(cell, val, bold=str(val).endswith('*'), size=8, color=txt_col)
                    _set_borders(cell, bottom=row_bot, left=(B_GROUP if ii == 0 else B_NONE), right=(B_GROUP if ii == 4 and gi < 2 else B_NONE))

    # Table footnote
    fn = doc.add_paragraph()
    fn.paragraph_format.space_before = Pt(4)
    fn.paragraph_format.space_after = Pt(0)
    fn.paragraph_format.line_spacing = 1.05
    r_fn = fn.add_run(
        'Notes: Units for Mean 95% Prediction Interval (PI) Width and Mean Absolute Error (MAE) are percentage points for '
        'bare ground cover (BGR), herbaceous cover (HP), woody cover (WP), and canopy gap fraction (CGF) bins, and meters (m) '
        'for mean fetch (MF). Canopy gap fraction bins (cm) were evaluated exclusively at the 5 cm pixel resolution approximating '
        'continuous line sampling (dashes indicate untested intervals). Asterisks (*) denote Theil–Sen slopes significantly different '
        'from 1.0 based on a one-tailed Mann–Kendall test on residual errors (α = 0.05).'
    )
    r_fn.font.name = 'Calibri'
    r_fn.font.size = Pt(8)
    r_fn.italic = True
    r_fn.font.color.rgb = RGBColor(0x4B, 0x55, 0x63)

    docx_table_path = r'C:\Users\andre\ScatterPlots\Combined_Error_Summary_Table.docx'
    doc.save(docx_table_path)
    print(f"Formatted Word table (standard 1.0\" margins) saved to {docx_table_path}")
except ImportError:
    print("Note: Install 'python-docx' (pip install python-docx) to auto-export the formatted Word table.")
    
