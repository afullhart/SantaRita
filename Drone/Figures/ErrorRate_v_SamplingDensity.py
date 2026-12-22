import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnchoredOffsetbox, TextArea, HPacker, VPacker
import os
from scipy.optimize import curve_fit
from itertools import permutations

# --- DIRECTORIES & SETUP ---
data_folder = r'C:\Users\andre\ScatterPlots'
out_folder = r'C:\Users\andre\ScatterPlots\Random_Sampling'

if not os.path.exists(out_folder):
    os.makedirs(out_folder)

csv_files = {
    '10m_Grid': 'SRER_Grid_10m_Random.csv',
    '30m_Grid': 'SRER_Grid_30m_Random.csv',
    '110m_NRI': 'SRER_NRI_Plots_110m_Random.csv'
}

fit_results = {'10m_Grid': {}, '30m_Grid': {}, '110m_NRI': {}}
fit_params = {'10m_Grid': {}, '30m_Grid': {}, '110m_NRI': {}}
data_cache = {}

gap_cats = {
    'Gap_0_24': 'Canopy Gap: 0-24 cm',
    'Gap_25_50': 'Canopy Gap: 25-50 cm',
    'Gap_51_100': 'Canopy Gap: 51-100 cm',
    'Gap_101_200': 'Canopy Gap: 101-200 cm',
    'Gap_gt_200': 'Canopy Gap: >200 cm'
}
gap_keys = list(gap_cats.keys())
gap_coords = [(2, 1), (3, 0), (3, 1), (4, 0), (4, 1)]

# --- TARGET MARGINAL-RETURN SLOPES (|dy/dx|) ---
TARGET_SLOPE_COVER = 0.01      # 1 pp per 100 points (0.01 pp/pt)
TARGET_SLOPE_MF    = 0.00001   # 1 mm (0.001 m) per 100 points (1e-5 m/pt)
TARGET_SLOPE_CGF   = 0.01      # 1 pp per 100 m transect (0.01 pp/m)
TARGET_SLOPE_LEGEND_LABEL = 'Target Slope: 1 pp / 100 pts\n(MF: 1 mm / 100 pts; CGF: 1 pp / 100 m)'


# --- METRIC, POWER LAW, & EQUATION HELPERS ---
def calc_mre(sampled_series, exact_series):
    """Per-plot Mean Relative Error (%) strictly filtered to exact > 0."""
    valid = sampled_series.notna() & exact_series.notna() & (exact_series > 0)
    if not valid.any():
        return np.nan
    return float((np.abs(sampled_series[valid] - exact_series[valid]) / exact_series[valid]).mean() * 100.0)

def power_law(x, a, b, c):
    return a * np.power(x, -b) + c

def format_c_term(c_val):
    """Formats the constant offset c with a single sign and prevents '- 0.00'."""
    c_rounded = round(float(c_val), 2)
    if c_rounded < 0:
        return f"- {abs(c_rounded):.2f}"
    return f"+ {abs(c_rounded):.2f}"

def calc_target_slope_point(a, b, c_param, target_slope, x_min, x_max):
    """Analytically solves |dy/dx| = target_slope for y = a * x^(-b) + c.
    Returns (x_star, y_star) if a valid point lies within [x_min, x_max], else None.
    """
    if target_slope is None or target_slope <= 0 or a <= 0 or b <= 0:
        return None
    x_star = np.power((a * b) / target_slope, 1.0 / (b + 1.0))
    if x_min <= x_star <= x_max:
        y_star = power_law(x_star, a, b, c_param)
        return float(x_star), float(y_star)
    return None

def add_colored_eq_box(ax, eq_rows, fontsize=13, anchor=(0.98, 0.96), alpha=0.85, pad=0.30, h_sep=4, v_sep=3):
    """Draws a rounded equation box with curve-colored bold labels and black equations."""
    packed_rows = []
    for lbl_text, lbl_color, eq_rhs in eq_rows:
        lbl_area = TextArea(f'{lbl_text}:', textprops=dict(color=lbl_color, fontsize=fontsize, fontweight='bold'))
        eq_area = TextArea(eq_rhs, textprops=dict(color='black', fontsize=fontsize))
        packed_rows.append(HPacker(children=[lbl_area, eq_area], align='baseline', pad=0, sep=h_sep))

    vbox = VPacker(children=packed_rows, align='right', pad=0, sep=v_sep)
    eq_box = AnchoredOffsetbox(
        loc='upper right',
        child=vbox,
        pad=pad,
        frameon=True,
        bbox_to_anchor=anchor,
        bbox_transform=ax.transAxes,
        borderpad=0.0,
    )
    eq_box.patch.set_boxstyle('round,pad=0.25')
    eq_box.patch.set_facecolor('white')
    eq_box.patch.set_alpha(alpha)
    eq_box.patch.set_edgecolor('gray')
    eq_box.set_zorder(8)
    ax.add_artist(eq_box)
    return eq_box


# --- HELPER FUNCTION FOR STANDARD PLOTTING ---
def plot_error_convergence(ax, x_vals, mae_errs, rel_errs, title, x_label, y_label, combined_fits=None, plot_secondary=True, extra_curves=None, mae_label='Absolute Error', zoom_to_fit=False):
    color_mae = 'tab:red'
    color_rel = 'tab:blue'
    color_fit_main = 'black'
    
    axis_font_color = color_mae if plot_secondary else 'black'
    
    ax.set_title(title, fontsize=18, fontweight='bold')
    ax.set_xlabel(x_label, fontsize=16)
    ax.set_ylabel(y_label, color=axis_font_color, fontsize=16)
    
    l1 = ax.plot(x_vals, mae_errs, marker='s', linestyle='-', color=color_mae, alpha=0.4, label=mae_label)
    ax.tick_params(axis='y', labelcolor=axis_font_color, labelsize=14)
    ax.tick_params(axis='x', labelsize=14)
    
    return_data = {'eq_text': "Fit Failed", 'params': None}
    
    x_arr = np.array(x_vals, dtype=float)
    y_arr = np.array(mae_errs, dtype=float)
    
    valid_mask = ~np.isnan(y_arr) & ~np.isnan(x_arr)
    x_valid = x_arr[valid_mask]
    y_valid = y_arr[valid_mask]
    
    fit_mask = x_valid >= 5
    x_fit = x_valid[fit_mask]
    y_fit = y_valid[fit_mask]
    
    l2, l_extra = [], []
    y_min_zoom, y_max_zoom = np.inf, -np.inf
    
    if len(y_fit) > 0:
        y_min_zoom = min(y_min_zoom, np.min(y_fit))
        y_max_zoom = max(y_max_zoom, np.max(y_fit))
    
    if len(x_fit) >= 3:
        try:
            p0 = [np.max(y_fit), 0.5, np.min(y_fit)]
            bounds = ([-np.inf, 0.01, -np.inf], [np.inf, 5.0, np.inf])
            
            params, _ = curve_fit(power_law, x_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
            a, b, c = params
            
            x_smooth = np.geomspace(np.min(x_fit), np.max(x_fit), 200)
            y_smooth = power_law(x_smooth, a, b, c)
            
            main_fit_label = r'Power Law Fit ($x \geq 5$)' if combined_fits is None else r'Fit: 110m NRI'
            l2 = ax.plot(x_smooth, y_smooth, linestyle='--', color=color_fit_main, linewidth=2, label=main_fit_label)
            
            y_pred = power_law(x_fit, a, b, c)
            ss_res = np.sum((y_fit - y_pred) ** 2)
            ss_tot = np.sum((y_fit - np.mean(y_fit)) ** 2)
            r2 = 1 - (ss_res / ss_tot)
            
            r2_str = ">0.999" if r2 > 0.999 else f"{r2:.3f}"
            c_str = format_c_term(c)
            
            eq_text_return = fr'$y = {a:.2f}x^{{-{b:.2f}}} {c_str} \ \ \ (R^2 = {r2_str})$'
            return_data = {'eq_text': eq_text_return, 'params': (a, b, c, np.min(x_fit), np.max(x_fit))}
            
            if extra_curves is not None:
                extra_colors = {'10m_Grid': 'tab:green', '30m_Grid': 'tab:orange'}
                extra_styles = {'10m_Grid': ':', '30m_Grid': '-.'}
                
                for scale_key, p_tuple in extra_curves.items():
                    if p_tuple is not None:
                        ea, eb, ec, ex_min, ex_max = p_tuple
                        ex_smooth = np.geomspace(ex_min, ex_max, 200)
                        ey_smooth = power_law(ex_smooth, ea, eb, ec)
                        
                        mask_zoom = ex_smooth >= 5
                        if np.any(mask_zoom):
                            y_min_zoom = min(y_min_zoom, np.min(ey_smooth[mask_zoom]))
                            y_max_zoom = max(y_max_zoom, np.max(ey_smooth[mask_zoom]))
                            
                        lbl = scale_key.replace('_', ' ')
                        l_extra += ax.plot(ex_smooth, ey_smooth, 
                                         linestyle=extra_styles.get(scale_key, '-'), 
                                         color=extra_colors.get(scale_key, 'gray'), 
                                         linewidth=2, label=f'{lbl}')

            if combined_fits is not None:
                eq_10 = combined_fits['10m_Grid'].get(title, "N/A")
                eq_30 = combined_fits['30m_Grid'].get(title, "N/A")
                
                display_text = (
                    r'$\bf{10m:}$ ' + eq_10 + '\n' +
                    r'$\bf{30m:}$ ' + eq_30 + '\n' +
                    r'$\bf{110m:}$ ' + eq_text_return
                )
            else:
                display_text = fr'$y = {a:.2f}x^{{-{b:.2f}}} {c_str}$' + '\n' + fr'$R^2 = {r2_str}$'
                
            ax.text(0.95, 0.95, display_text, transform=ax.transAxes, fontsize=14,
                  verticalalignment='top', horizontalalignment='right',
                  bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))
            
        except Exception as e:
            print(f"Warning: Could not fit curve for {title} - {e}")

    ax.set_xscale('log')
    
    if zoom_to_fit:
        filtered_x_vals = [x for x in x_vals if x >= 5]
        ax.set_xticks(filtered_x_vals)
        ax.set_xticklabels([str(x) for x in filtered_x_vals], rotation=45)
        if filtered_x_vals:
            ax.set_xlim(left=min(filtered_x_vals) * 0.9, right=max(filtered_x_vals) * 1.1)
    else:
        ax.set_xticks(x_vals)
        ax.set_xticklabels([str(x) for x in x_vals], rotation=45)
        
    ax.grid(True, which="major", ls="--", alpha=0.5)

    if zoom_to_fit and y_min_zoom != np.inf and y_max_zoom != -np.inf:
        y_margin = (y_max_zoom - y_min_zoom) * 0.1
        if y_margin == 0:
            y_margin = y_max_zoom * 0.1
        ax.set_ylim(max(0, y_min_zoom - y_margin), y_max_zoom + y_margin)

    l3 = []
    if plot_secondary and rel_errs is not None:
        ax2 = ax.twinx()
        ax2.set_ylabel('Mean Relative % Error', color=color_rel, fontsize=16)
        l3 = ax2.plot(x_vals, rel_errs, marker='o', linestyle='-', color=color_rel, alpha=0.4, label='Relative % Error')
        ax2.tick_params(axis='y', labelcolor=color_rel, labelsize=14)

    lines = l1 + l3 + l_extra + l2 
    labels = [l.get_label() for l in lines]
    
    return return_data, lines, labels


# --- HELPER FUNCTION FOR SUBSET PLOTTING ---
def plot_subset_convergence(ax, x_vals, mae_dict, title, x_label, y_label, target_slope=None):
    colors = ['tab:blue', 'tab:orange', 'tab:green']
    styles = ['-', '--', '-.']
    
    ax.set_title(title, fontsize=18, fontweight='bold')
    ax.set_xlabel(x_label, fontsize=16)
    ax.set_ylabel(y_label, color='black', fontsize=16) 
    ax.tick_params(axis='y', labelsize=14, labelcolor='black')
    ax.tick_params(axis='x', labelsize=14)
    
    eq_rows, all_lines = [], []
    slope_markers = []
    x_arr = np.array(x_vals, dtype=float)
    
    y_min_zoom = np.inf
    y_max_zoom = -np.inf
    
    for i, (subset_name, mae_errs) in enumerate(mae_dict.items()):
        c = colors[i % len(colors)]
        ls = styles[i % len(styles)]
        
        ax.plot(x_vals, mae_errs, marker='s', linestyle='', color=c, alpha=0.3)
        
        y_arr = np.array(mae_errs, dtype=float)
        valid_mask = ~np.isnan(y_arr) & ~np.isnan(x_arr)
        x_valid = x_arr[valid_mask]
        y_valid = y_arr[valid_mask]
        
        fit_mask = x_valid >= 5
        x_fit = x_valid[fit_mask]
        y_fit = y_valid[fit_mask]
        
        if len(y_fit) > 0:
            y_min_zoom = min(y_min_zoom, np.min(y_fit))
            y_max_zoom = max(y_max_zoom, np.max(y_fit))
        
        if len(x_fit) >= 3:
            try:
                p0 = [np.max(y_fit), 0.5, np.min(y_fit)]
                bounds = ([-np.inf, 0.01, -np.inf], [np.inf, 5.0, np.inf])
                params, _ = curve_fit(power_law, x_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
                a, b, c_param = params
                
                x_smooth = np.geomspace(np.min(x_fit), np.max(x_fit), 200)
                y_smooth = power_law(x_smooth, a, b, c_param)
                
                l = ax.plot(x_smooth, y_smooth, linestyle=ls, color=c, linewidth=2, label=f'{subset_name}')
                all_lines.extend(l)

                pt_star = calc_target_slope_point(a, b, c_param, target_slope, np.min(x_fit), np.max(x_fit))
                if pt_star is not None:
                    x_star, y_star = pt_star
                    slope_markers.append((subset_name, x_star, y_star, c))
                
                y_pred = power_law(x_fit, a, b, c_param)
                ss_res = np.sum((y_fit - y_pred) ** 2)
                ss_tot = np.sum((y_fit - np.mean(y_fit)) ** 2)
                r2 = 1 - (ss_res / ss_tot)
                
                r2_str = ">0.999" if r2 > 0.999 else f"{r2:.3f}"
                c_str = format_c_term(c_param)
                eq_rhs = fr'$y = {a:.2f}x^{{-{b:.2f}}} {c_str} \ (R^2 = {r2_str})$'
                eq_rows.append((subset_name, c, eq_rhs))
            except Exception as e:
                eq_rows.append((subset_name, c, 'Fit Failed'))
        else:
            eq_rows.append((subset_name, c, 'Not enough data'))

    ax.set_xscale('log')
    
    filtered_x_vals = [x for x in x_vals if x >= 5]
    ax.set_xticks(filtered_x_vals)
    ax.set_xticklabels([str(x) for x in filtered_x_vals], rotation=45)
    
    if filtered_x_vals:
        ax.set_xlim(left=min(filtered_x_vals) * 0.9, right=max(filtered_x_vals) * 1.1)

    ax.grid(True, which="major", ls="--", alpha=0.5)
    
    if y_min_zoom != np.inf and y_max_zoom != -np.inf:
        y_span = y_max_zoom - y_min_zoom
        if y_span == 0:
            y_span = y_max_zoom
        y_top_pad = y_span * (0.16 if target_slope is not None else 0.10)
        y_bot_pad = y_span * 0.10
        ax.set_ylim(max(0, y_min_zoom - y_bot_pad), y_max_zoom + y_top_pad)

    # Plot target-slope diamond markers, vertical drop-lines, and non-overlapping labels
    if slope_markers:
        x_lo, x_hi = ax.get_xlim()
        y_lo, y_hi = ax.get_ylim()
        log_lo, log_hi = np.log10(x_lo), np.log10(x_hi)

        marker_items = []
        for subset_name, x_star, y_star, c in slope_markers:
            ax.vlines(x_star, max(0, y_lo), y_star, colors=c, linestyles=':', linewidth=1.2, alpha=0.65, zorder=4)
            ax.plot(
                x_star, y_star, marker='D', markersize=7.8,
                markerfacecolor='white', markeredgecolor=c, markeredgewidth=2.0,
                linestyle='', zorder=6
            )
            fx = (np.log10(x_star) - log_lo) / (log_hi - log_lo)
            fy = (y_star - y_lo) / (y_hi - y_lo)
            marker_items.append((subset_name, x_star, y_star, c, fx, fy))
            print(f"  [Cover Subset | {title} | {subset_name}] x* = {x_star:.1f}, y(x*) = {y_star:.4f}")

        # Fan labels horizontally in the open corridor below the equation box
        marker_items.sort(key=lambda item: (item[4], item[5]))
        min_dx = 0.095
        y_ceil = 0.41

        slot_xs = [item[4] + 0.02 for item in marker_items]
        for idx in range(1, len(slot_xs)):
            if slot_xs[idx] < slot_xs[idx - 1] + min_dx:
                slot_xs[idx] = slot_xs[idx - 1] + min_dx
        if slot_xs[-1] > 0.90:
            shift = slot_xs[-1] - 0.90
            slot_xs = [sx - shift for sx in slot_xs]

        slot_ys = [min(max(item[5] + 0.11, 0.22), y_ceil) for item in marker_items]
        if len(marker_items) > 1 and (marker_items[-1][4] - marker_items[0][4]) < 0.12:
            common_ty = min(max(item[5] for item in marker_items) + 0.11, y_ceil)
            slot_ys = [common_ty] * len(marker_items)

        slots = list(zip(slot_xs, slot_ys))

        # Assign markers to slots minimizing total visual leader-line length (crossing-free)
        aspect_x = 2.6
        best_perm = min(
            permutations(range(len(slots))),
            key=lambda p: sum(
                np.hypot((slots[p[i]][0] - marker_items[i][4]) * aspect_x,
                         slots[p[i]][1] - marker_items[i][5])
                for i in range(len(marker_items))
            )
        )

        for i, item in enumerate(marker_items):
            subset_name, x_star, y_star, c, fx, fy = item
            tx, ty = slots[best_perm[i]]
            ax.annotate(
                f'{int(round(x_star))}',
                xy=(x_star, y_star), xycoords='data',
                xytext=(tx, ty), textcoords='axes fraction',
                fontsize=11, fontweight='bold', color=c,
                ha='center', va='bottom',
                bbox=dict(boxstyle='round,pad=0.12', facecolor='white', edgecolor='none', alpha=0.85),
                arrowprops=dict(arrowstyle='-', color=c, lw=1.0, alpha=0.8),
                zorder=7
            )

    add_colored_eq_box(ax, eq_rows, fontsize=13, anchor=(0.98, 0.96), alpha=0.85)
            
    return all_lines


# --- HELPER TO OVERLAY COMPARISON FITS ---
def plot_comparison_convergence(ax, x_pts, y_pts, label_pts, x_lines, y_lines, label_lines, title, x_label, y_label):
    ax.set_title(title, fontsize=18, fontweight='bold')
    ax.set_xlabel(x_label, fontsize=16)
    ax.set_ylabel(y_label, color='black', fontsize=16) 
    ax.tick_params(axis='y', labelsize=14, labelcolor='black')
    ax.tick_params(axis='x', labelsize=14)
    
    y_min_zoom = np.inf
    y_max_zoom = -np.inf
    all_lines = []
    eq_texts = []
    
    colors = ['tab:red', 'tab:blue']
    styles = ['--', '-']
    datasets = [(x_pts, y_pts, label_pts), (x_lines, y_lines, label_lines)]
    
    for i, (x_vals, mae_errs, label_name) in enumerate(datasets):
        c = colors[i]
        ls = styles[i]
        
        short_label = 'Points' if i == 0 else 'Lines'
        
        ax.plot(x_vals, mae_errs, marker='s', linestyle='', color=c, alpha=0.3)
        
        x_arr = np.array(x_vals, dtype=float)
        y_arr = np.array(mae_errs, dtype=float)
        valid_mask = ~np.isnan(y_arr) & ~np.isnan(x_arr)
        x_valid = x_arr[valid_mask]
        y_valid = y_arr[valid_mask]
        
        fit_mask = x_valid >= 5
        x_fit = x_valid[fit_mask]
        y_fit = y_valid[fit_mask]
        
        if len(y_fit) > 0:
            y_min_zoom = min(y_min_zoom, np.min(y_fit))
            y_max_zoom = max(y_max_zoom, np.max(y_fit))
            
        if len(x_fit) >= 3:
            try:
                p0 = [np.max(y_fit), 0.5, np.min(y_fit)]
                bounds = ([-np.inf, 0.01, -np.inf], [np.inf, 5.0, np.inf])
                params, _ = curve_fit(power_law, x_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
                a, b, c_param = params
                
                x_smooth = np.geomspace(np.min(x_fit), np.max(x_fit), 200)
                y_smooth = power_law(x_smooth, a, b, c_param)
                
                l = ax.plot(x_smooth, y_smooth, linestyle=ls, color=c, linewidth=2, label=label_name)
                all_lines.extend(l)
                
                y_pred = power_law(x_fit, a, b, c_param)
                ss_res = np.sum((y_fit - y_pred) ** 2)
                ss_tot = np.sum((y_fit - np.mean(y_fit)) ** 2)
                r2 = 1 - (ss_res / ss_tot)
                
                r2_str = ">0.999" if r2 > 0.999 else f"{r2:.3f}"
                c_str = format_c_term(c_param)
                eq_texts.append(fr'$\bf{{{short_label}:}}$ $y = {a:.2f}x^{{-{b:.2f}}} {c_str} \ (R^2 = {r2_str})$')
            except Exception as e:
                eq_texts.append(fr'$\bf{{{short_label}:}}$ Fit Failed')
        else:
            eq_texts.append(fr'$\bf{{{short_label}:}}$ Not enough data')

    ax.set_xscale('log')
    
    comb_x = sorted(list(set(x_pts) | set(x_lines)))
    filtered_x_vals = [x for x in comb_x if x >= 5]
    ax.set_xticks(filtered_x_vals)
    ax.set_xticklabels([str(x) for x in filtered_x_vals], rotation=45)
    
    if filtered_x_vals:
        ax.set_xlim(left=min(filtered_x_vals) * 0.9, right=max(filtered_x_vals) * 1.1)

    ax.grid(True, which="major", ls="--", alpha=0.5)
    
    if y_min_zoom != np.inf and y_max_zoom != -np.inf:
        y_margin = (y_max_zoom - y_min_zoom) * 0.1
        if y_margin == 0:
            y_margin = y_max_zoom * 0.1 
        ax.set_ylim(max(0, y_min_zoom - y_margin), y_max_zoom + y_margin)
    
    display_text = '\n'.join(eq_texts)
    ax.text(0.95, 0.95, display_text, transform=ax.transAxes, fontsize=14,
            verticalalignment='top', horizontalalignment='right',
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.8, edgecolor='gray'))
            
    return all_lines


# --- HELPERS TO BUILD LEGENDS ---
def build_master_legend(legend_ax, all_lines, all_labels, num_cols=1):
    handles_dict = {}
    for l, lbl in zip(all_lines, all_labels):
        if lbl not in handles_dict:
            handles_dict[lbl] = l
            
    legend_ax.axis('off')
    legend_ax.legend(handles_dict.values(), handles_dict.keys(), loc='center right', ncol=num_cols, fontsize=16, frameon=True, borderpad=1.5, title="Metric Legend", title_fontsize=18)

def build_bottom_legend(fig, all_lines, all_labels, num_cols=3, y_anchor=0.015):
    handles_dict = {}
    for l, lbl in zip(all_lines, all_labels):
        if lbl not in handles_dict:
            handles_dict[lbl] = l

    fig.legend(
        handles_dict.values(),
        handles_dict.keys(),
        loc='lower center',
        ncol=num_cols,
        fontsize=14,
        frameon=True,
        borderpad=1.0,
        bbox_to_anchor=(0.5, y_anchor),
    )


# =========================================================================================
# --- GENERATE INITIAL 3 FIGURES (RANDOM POINTS: 2x2 GRID) ---
# =========================================================================================
for scale_name, csv_filename in csv_files.items():
    csv_path = os.path.join(data_folder, csv_filename)
    
    if not os.path.exists(csv_path):
        print(f"Skipping {scale_name}: Could not find {csv_path}")
        continue
        
    print(f"\n--- Generating Random Point Plots for {scale_name} ---")
    df = pd.read_csv(csv_path)

    pt_cols = [c for c in df.columns if c.startswith('BGR_pt_')]
    if not pt_cols:
        continue
    points = sorted([int(c.split('_')[-1]) for c in pt_cols])

    bgr_mae, bgr_rel = [], []
    herb_mae, herb_rel = [], []
    woody_mae, woody_rel = [], []
    fetch_mae, fetch_rel = [], []

    for pt in points:
        b_col = f'BGR_pt_{pt}'
        bgr_mae.append(np.abs(df[b_col] - df['BGR_Exact']).mean())
        bgr_rel.append(calc_mre(df[b_col], df['BGR_Exact']))
        
        h_col = f'Herb_Pct_pt_{pt}'
        if h_col in df.columns and 'Herb_Pct_Exact' in df.columns:
            herb_mae.append(np.abs(df[h_col] - df['Herb_Pct_Exact']).mean())
            herb_rel.append(calc_mre(df[h_col], df['Herb_Pct_Exact']))
        else:
            herb_mae.append(np.nan)
            herb_rel.append(np.nan)

        w_col = f'Woody_Pct_pt_{pt}'
        if w_col in df.columns and 'Woody_Pct_Exact' in df.columns:
            woody_mae.append(np.abs(df[w_col] - df['Woody_Pct_Exact']).mean())
            woody_rel.append(calc_mre(df[w_col], df['Woody_Pct_Exact']))
        else:
            woody_mae.append(np.nan)
            woody_rel.append(np.nan)

        f_col = f'Fetch_pt_{pt}'
        fetch_mae.append(np.abs(df[f_col] - df['Fetch_Exact']).mean())
        fetch_rel.append(calc_mre(df[f_col], df['Fetch_Exact']))

    data_cache[scale_name] = {
        'points': points,
        'bgr_mae': bgr_mae, 'bgr_rel': bgr_rel,
        'herb_mae': herb_mae, 'herb_rel': herb_rel,
        'woody_mae': woody_mae, 'woody_rel': woody_rel,
        'fetch_mae': fetch_mae, 'fetch_rel': fetch_rel,
    }

    fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(16, 11))
    master_lines, master_labels = [], []

    res_bgr, l, lbl = plot_error_convergence(axes[0, 0], points, bgr_mae, bgr_rel, 'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    fit_results[scale_name]['Bare Ground Percentage'] = res_bgr['eq_text']
    fit_params[scale_name]['Bare Ground Percentage'] = res_bgr['params']
    master_lines.extend(l); master_labels.extend(lbl)

    res_herb, l, lbl = plot_error_convergence(axes[0, 1], points, herb_mae, herb_rel, 'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    fit_results[scale_name]['Herb Cover Percentage'] = res_herb['eq_text']
    fit_params[scale_name]['Herb Cover Percentage'] = res_herb['params']
    master_lines.extend(l); master_labels.extend(lbl)
    
    res_woody, l, lbl = plot_error_convergence(axes[1, 0], points, woody_mae, woody_rel, 'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    fit_results[scale_name]['Woody Cover Percentage'] = res_woody['eq_text']
    fit_params[scale_name]['Woody Cover Percentage'] = res_woody['params']
    master_lines.extend(l); master_labels.extend(lbl)

    res_fetch, l, lbl = plot_error_convergence(axes[1, 1], points, fetch_mae, fetch_rel, 'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)')
    fit_results[scale_name]['Mean Fetch'] = res_fetch['eq_text']
    fit_params[scale_name]['Mean Fetch'] = res_fetch['params']
    master_lines.extend(l); master_labels.extend(lbl)

    build_bottom_legend(fig, master_lines, master_labels, num_cols=3, y_anchor=0.015)

    fig.suptitle(f'Convergence of Random Point Metrics to Exact Values ({scale_name.replace("_", " ")})', fontsize=22, fontweight='bold', y=0.97)
    fig.tight_layout(rect=[0, 0.08, 1, 0.94], pad=2.5)  

    output_img_path = os.path.join(out_folder, f'{scale_name}_Convergence.svg')
    plt.savefig(output_img_path, format='svg', dpi=300)
    plt.close() 
    print(f"Saved figure to: {output_img_path}")


# =========================================================================================
# --- GENERATE 4TH SUMMARY FIGURE (POINTS: 2x2 GRID) ---
# =========================================================================================
if '110m_NRI' in data_cache:
    print(f"\n--- Generating Cross-Scale Summary Plot (Random Points, 110m NRI Base) ---")
    c_data = data_cache['110m_NRI']
    
    fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(16, 11))
    master_lines, master_labels = [], []

    def get_extra_curves(metric_title):
        return {
            '10m_Grid': fit_params['10m_Grid'].get(metric_title),
            '30m_Grid': fit_params['30m_Grid'].get(metric_title)
        }

    summary_mae_label = 'Mean Absolute Error (110m NRI; 10m & 30m not shown)'

    _, l, lbl = plot_error_convergence(axes[0, 0], c_data['points'], c_data['bgr_mae'], None, 
                   'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', 
                   combined_fits=fit_results, plot_secondary=False, extra_curves=get_extra_curves('Bare Ground Percentage'), mae_label=summary_mae_label, zoom_to_fit=True)
    master_lines.extend(l); master_labels.extend(lbl)
    
    _, l, lbl = plot_error_convergence(axes[0, 1], c_data['points'], c_data['herb_mae'], None,  
                   'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', 
                   combined_fits=fit_results, plot_secondary=False, extra_curves=get_extra_curves('Herb Cover Percentage'), mae_label=summary_mae_label, zoom_to_fit=True)
    master_lines.extend(l); master_labels.extend(lbl)

    _, l, lbl = plot_error_convergence(axes[1, 0], c_data['points'], c_data['woody_mae'], None, 
                   'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', 
                   combined_fits=fit_results, plot_secondary=False, extra_curves=get_extra_curves('Woody Cover Percentage'), mae_label=summary_mae_label, zoom_to_fit=True)
    master_lines.extend(l); master_labels.extend(lbl)
    
    _, l, lbl = plot_error_convergence(axes[1, 1], c_data['points'], c_data['fetch_mae'], None, 
                   'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)', 
                   combined_fits=fit_results, plot_secondary=False, extra_curves=get_extra_curves('Mean Fetch'), mae_label=summary_mae_label, zoom_to_fit=True)
    master_lines.extend(l); master_labels.extend(lbl)

    build_bottom_legend(fig, master_lines, master_labels, num_cols=2, y_anchor=0.01)

    fig.suptitle('Random Point Convergence Summary Across Spatial Scales (Mapped to 110m NRI Base)', fontsize=20, fontweight='bold', y=0.97)
    fig.tight_layout(rect=[0, 0.10, 1, 0.94], pad=2.5)  

    summary_img_path = os.path.join(out_folder, '110m_NRI_CrossScale_Summary.svg')
    plt.savefig(summary_img_path, format='svg', dpi=300)
    plt.close() 
    print(f"Saved summary figure to: {summary_img_path}")


# =========================================================================================
# --- GENERATE 5TH FIGURE: SUBSET SUMMARY (POINTS: 2x2 GRID) ---
# =========================================================================================
if '110m_NRI' in data_cache:
    print(f"\n--- Generating Subset Summary Plot (Random Points, 110m NRI Base) ---")
    
    df_110 = pd.read_csv(os.path.join(data_folder, csv_files['110m_NRI']))
    
    bgr_masks = {
        '<17.5% BGR': df_110['BGR_Exact'] < 17.5,
        '17.5-35% BGR': (df_110['BGR_Exact'] >= 17.5) & (df_110['BGR_Exact'] <= 35.0),
        '>35% BGR': df_110['BGR_Exact'] > 35.0
    }
    
    hp_masks = {
        '<40% HP': df_110['Herb_Pct_Exact'] < 40.0,
        '40-60% HP': (df_110['Herb_Pct_Exact'] >= 40.0) & (df_110['Herb_Pct_Exact'] <= 60.0),
        '>60% HP': df_110['Herb_Pct_Exact'] > 60.0
    }
    
    wp_masks = {
        '<22.5% WP': df_110['Woody_Pct_Exact'] < 22.5,
        '22.5-42.5% WP': (df_110['Woody_Pct_Exact'] >= 22.5) & (df_110['Woody_Pct_Exact'] <= 42.5),
        '>42.5% WP': df_110['Woody_Pct_Exact'] > 42.5
    }
    
    c_points = data_cache['110m_NRI']['points']
    
    def compute_mae_dict_5(masks, col_prefix, exact_col, x_vals):
        mae_dict = {}
        for s_name, mask in masks.items():
            sub_df = df_110[mask]
            maes = []
            for x in x_vals:
                col = f'{col_prefix}{x}'
                if col in sub_df.columns and exact_col in sub_df.columns:
                    maes.append(np.abs(sub_df[col] - sub_df[exact_col]).mean())
                else:
                    maes.append(np.nan)
            mae_dict[s_name] = maes
        return mae_dict

    bgr_mae_dict = compute_mae_dict_5(bgr_masks, 'BGR_pt_', 'BGR_Exact', c_points)
    herb_mae_dict = compute_mae_dict_5(hp_masks, 'Herb_Pct_pt_', 'Herb_Pct_Exact', c_points)
    woody_mae_dict = compute_mae_dict_5(wp_masks, 'Woody_Pct_pt_', 'Woody_Pct_Exact', c_points)
    fetch_mae_dict = compute_mae_dict_5(bgr_masks, 'Fetch_pt_', 'Fetch_Exact', c_points)

    fig_sub, axes_sub = plt.subplots(nrows=2, ncols=2, figsize=(16, 11))
    master_lines_sub = []
    
    l = plot_subset_convergence(axes_sub[0, 0], c_points, bgr_mae_dict, 'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    master_lines_sub.extend(l)
    
    l = plot_subset_convergence(axes_sub[0, 1], c_points, herb_mae_dict, 'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    master_lines_sub.extend(l)
    
    l = plot_subset_convergence(axes_sub[1, 0], c_points, woody_mae_dict, 'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    master_lines_sub.extend(l)
    
    l = plot_subset_convergence(axes_sub[1, 1], c_points, fetch_mae_dict, 'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)')
    master_lines_sub.extend(l)

    master_labels_sub = [line.get_label() for line in master_lines_sub]
    build_bottom_legend(fig_sub, master_lines_sub, master_labels_sub, num_cols=3, y_anchor=0.01)
    
    fig_sub.suptitle('Random Point Cover Subset Convergence Summary (110m NRI Base)', fontsize=20, fontweight='bold', y=0.97)
    fig_sub.tight_layout(rect=[0, 0.12, 1, 0.94], pad=2.5)  

    subset_img_path = os.path.join(out_folder, '110m_NRI_Subset_Summary.svg')
    plt.savefig(subset_img_path, format='svg', dpi=300)
    plt.close() 
    print(f"Saved subset summary figure to: {subset_img_path}")


# =========================================================================================
# --- GENERATE 6TH FIGURE: PURE RANDOM VS. 1M INTERVAL LINE SAMPLING (2x2 GRID) ---
# =========================================================================================
rl_csv_path = os.path.join(data_folder, 'SRER_NRI_Plots_110m_RandomLines.csv')

if os.path.exists(rl_csv_path) and '110m_NRI' in data_cache:
    print(f"\n--- Generating Comparison Plot (2x2: BGR, HP, WP, MF) ---")
    
    df_rl = pd.read_csv(rl_csv_path)
    c_data = data_cache['110m_NRI'] 
    
    pt_cols_rl = [c for c in df_rl.columns if c.startswith('BGR_pt_')]
    points_rl = sorted([int(c.split('_')[-1]) for c in pt_cols_rl])
    
    bgr_mae_rl, herb_mae_rl, woody_mae_rl, fetch_mae_rl = [], [], [], []
    
    for pt in points_rl:
        bgr_mae_rl.append(np.abs(df_rl[f'BGR_pt_{pt}'] - df_rl['BGR_Exact']).mean())
        if f'Herb_Pct_pt_{pt}' in df_rl.columns and 'Herb_Pct_Exact' in df_rl.columns:
            herb_mae_rl.append(np.abs(df_rl[f'Herb_Pct_pt_{pt}'] - df_rl['Herb_Pct_Exact']).mean())
        else:
            herb_mae_rl.append(np.nan)
            
        if f'Woody_Pct_pt_{pt}' in df_rl.columns and 'Woody_Pct_Exact' in df_rl.columns:
            woody_mae_rl.append(np.abs(df_rl[f'Woody_Pct_pt_{pt}'] - df_rl['Woody_Pct_Exact']).mean())
        else:
            woody_mae_rl.append(np.nan)
            
        fetch_mae_rl.append(np.abs(df_rl[f'Fetch_pt_{pt}'] - df_rl['Fetch_Exact']).mean())

    fig_comp, axes_comp = plt.subplots(nrows=2, ncols=2, figsize=(14, 10))
    master_lines_comp = []

    l = plot_comparison_convergence(axes_comp[0, 0], 
                                    c_data['points'], c_data['bgr_mae'], 'Pure Random Points', 
                                    points_rl, bgr_mae_rl, '1m Interval Random Lines', 
                                    'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    master_lines_comp.extend(l)
    
    l = plot_comparison_convergence(axes_comp[0, 1], 
                                    c_data['points'], c_data['herb_mae'], 'Pure Random Points', 
                                    points_rl, herb_mae_rl, '1m Interval Random Lines', 
                                    'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    master_lines_comp.extend(l)
    
    l = plot_comparison_convergence(axes_comp[1, 0], 
                                    c_data['points'], c_data['woody_mae'], 'Pure Random Points', 
                                    points_rl, woody_mae_rl, '1m Interval Random Lines', 
                                    'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    master_lines_comp.extend(l)
    
    l = plot_comparison_convergence(axes_comp[1, 1], 
                                    c_data['points'], c_data['fetch_mae'], 'Pure Random Points', 
                                    points_rl, fetch_mae_rl, '1m Interval Random Lines', 
                                    'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)')
    master_lines_comp.extend(l)

    build_bottom_legend(fig_comp, master_lines_comp, [line.get_label() for line in master_lines_comp], num_cols=2, y_anchor=0.02)
    
    fig_comp.suptitle('Convergence Comparison: Points vs. Random Lines (110m NRI Base)', fontsize=20, fontweight='bold', y=0.96)
    fig_comp.tight_layout(rect=[0, 0.08, 1, 0.93], pad=2.5)  

    comp_img_path = os.path.join(out_folder, '110m_NRI_RandomLine_Comparison.svg')
    plt.savefig(comp_img_path, format='svg', dpi=300)
    plt.close() 
    print(f"Saved 2x2 comparison figure to: {comp_img_path}")


# =========================================================================================
# --- GENERATE RANDOM LINE CONVERGENCE FIGURES (ACROSS 3 SCALES: 5x2 GRID) ---
# =========================================================================================
rl_csv_files = {
    '10m_Grid': 'SRER_Grid_10m_RandomLines.csv',
    '30m_Grid': 'SRER_Grid_30m_RandomLines.csv',
    '110m_NRI': 'SRER_NRI_Plots_110m_RandomLines.csv'
}

fit_results_rl = {'10m_Grid': {}, '30m_Grid': {}, '110m_NRI': {}}
fit_params_rl = {'10m_Grid': {}, '30m_Grid': {}, '110m_NRI': {}}
data_cache_rl = {}

print(f"\n--- Generating Random Line Convergence Plots for all 3 scales ---")

for scale_name, csv_filename in rl_csv_files.items():
    csv_path = os.path.join(data_folder, csv_filename)
    if not os.path.exists(csv_path):
        print(f"Skipping {scale_name}: Could not find {csv_path}")
        continue
        
    df_rl_all = pd.read_csv(csv_path)
    
    pt_cols_rl_all = [c for c in df_rl_all.columns if c.startswith('BGR_pt_')]
    if not pt_cols_rl_all:
        continue
    points_rl_all = sorted([int(c.split('_')[-1]) for c in pt_cols_rl_all])

    ln_cols_rl_all = [c for c in df_rl_all.columns if c.startswith('Gap_0_24_L_')]
    lines_rl_all = sorted([int(c.split('_')[-1]) for c in ln_cols_rl_all])

    bgr_mae, bgr_rel = [], []
    herb_mae, herb_rel = [], []
    woody_mae, woody_rel = [], []
    fetch_mae, fetch_rel = [], []

    for pt in points_rl_all:
        bgr_mae.append(np.abs(df_rl_all[f'BGR_pt_{pt}'] - df_rl_all['BGR_Exact']).mean())
        bgr_rel.append(calc_mre(df_rl_all[f'BGR_pt_{pt}'], df_rl_all['BGR_Exact']))
        
        h_col = f'Herb_Pct_pt_{pt}'
        if h_col in df_rl_all.columns and 'Herb_Pct_Exact' in df_rl_all.columns:
            herb_mae.append(np.abs(df_rl_all[h_col] - df_rl_all['Herb_Pct_Exact']).mean())
            herb_rel.append(calc_mre(df_rl_all[h_col], df_rl_all['Herb_Pct_Exact']))
        else:
            herb_mae.append(np.nan)
            herb_rel.append(np.nan)

        w_col = f'Woody_Pct_pt_{pt}'
        if w_col in df_rl_all.columns and 'Woody_Pct_Exact' in df_rl_all.columns:
            woody_mae.append(np.abs(df_rl_all[w_col] - df_rl_all['Woody_Pct_Exact']).mean())
            woody_rel.append(calc_mre(df_rl_all[w_col], df_rl_all['Woody_Pct_Exact']))
        else:
            woody_mae.append(np.nan)
            woody_rel.append(np.nan)

        f_col = f'Fetch_pt_{pt}'
        fetch_mae.append(np.abs(df_rl_all[f_col] - df_rl_all['Fetch_Exact']).mean())
        fetch_rel.append(calc_mre(df_rl_all[f_col], df_rl_all['Fetch_Exact']))
        
    gap_data = {}
    for cat, title in gap_cats.items():
        g_mae, g_rel = [], []
        exact_col = f'{cat}_Exact'
        for ln in lines_rl_all:
            l_col = f'{cat}_L_{ln}'
            g_mae.append(np.abs(df_rl_all[l_col] - df_rl_all[exact_col]).mean())
            g_rel.append(calc_mre(df_rl_all[l_col], df_rl_all[exact_col]))
        gap_data[cat] = {'title': title, 'mae': g_mae, 'rel': g_rel}

    data_cache_rl[scale_name] = {
        'points': points_rl_all, 'lines': lines_rl_all,
        'bgr_mae': bgr_mae, 'bgr_rel': bgr_rel,
        'herb_mae': herb_mae, 'herb_rel': herb_rel,
        'woody_mae': woody_mae, 'woody_rel': woody_rel,
        'fetch_mae': fetch_mae, 'fetch_rel': fetch_rel,
        'gap_data': gap_data
    }

    if scale_name == '110m_NRI':
        print(f"\n[110m NRI Random Lines] Mean Relative Errors at Target Points:")
        for target_pt in [10, 100, 300, 1000]:
            if target_pt in points_rl_all:
                idx = points_rl_all.index(target_pt)
                print(f"  {target_pt:>4} Points -> BGR: {bgr_rel[idx]:>6.2f}% | Herb: {herb_rel[idx]:>6.2f}% | Woody: {woody_rel[idx]:>6.2f}% | Fetch: {fetch_rel[idx]:>6.2f}%")
            else:
                print(f"  {target_pt:>4} Points -> Data not available in dataset")

    fig_rl, axes_rl = plt.subplots(nrows=5, ncols=2, figsize=(18, 18))
    master_lines_rl, master_labels_rl = [], []
    
    res_bgr, l, lbl = plot_error_convergence(axes_rl[0, 0], points_rl_all, bgr_mae, bgr_rel, 'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    fit_results_rl[scale_name]['Bare Ground Percentage'] = res_bgr['eq_text']
    fit_params_rl[scale_name]['Bare Ground Percentage'] = res_bgr['params']
    master_lines_rl.extend(l); master_labels_rl.extend(lbl)
    
    res_herb, l, lbl = plot_error_convergence(axes_rl[1, 0], points_rl_all, herb_mae, herb_rel, 'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    fit_results_rl[scale_name]['Herb Cover Percentage'] = res_herb['eq_text']
    fit_params_rl[scale_name]['Herb Cover Percentage'] = res_herb['params']
    master_lines_rl.extend(l); master_labels_rl.extend(lbl)
    
    res_woody, l, lbl = plot_error_convergence(axes_rl[1, 1], points_rl_all, woody_mae, woody_rel, 'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)')
    fit_results_rl[scale_name]['Woody Cover Percentage'] = res_woody['eq_text']
    fit_params_rl[scale_name]['Woody Cover Percentage'] = res_woody['params']
    master_lines_rl.extend(l); master_labels_rl.extend(lbl)
    
    res_fetch, l, lbl = plot_error_convergence(axes_rl[2, 0], points_rl_all, fetch_mae, fetch_rel, 'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)')
    fit_results_rl[scale_name]['Mean Fetch'] = res_fetch['eq_text']
    fit_params_rl[scale_name]['Mean Fetch'] = res_fetch['params']
    master_lines_rl.extend(l); master_labels_rl.extend(lbl)
    
    for i, cat in enumerate(gap_keys):
        r, c = gap_coords[i]
        cat_title = gap_data[cat]['title']
        res_gap, l, lbl = plot_error_convergence(axes_rl[r, c], lines_rl_all, gap_data[cat]['mae'], gap_data[cat]['rel'], cat_title, 'Virtual Transect Length in Meters (Log Scale)', 'Absolute Error (pp)')
        fit_results_rl[scale_name][cat_title] = res_gap['eq_text']
        fit_params_rl[scale_name][cat_title] = res_gap['params']
        master_lines_rl.extend(l); master_labels_rl.extend(lbl)
        
    build_master_legend(axes_rl[0, 1], master_lines_rl, master_labels_rl)

    fig_rl.suptitle(f'Convergence of Random Line Metrics to Exact Values ({scale_name.replace("_", " ")})', fontsize=28, fontweight='bold', y=0.99)
    fig_rl.tight_layout(pad=3.0)  

    rl_img_path = os.path.join(out_folder, f'{scale_name}_RandomLines_Convergence.svg')
    plt.savefig(rl_img_path, format='svg', dpi=300)
    plt.close() 
    print(f"Saved Random Lines figure to: {rl_img_path}")


# =========================================================================================
# --- GENERATE CROSS-SCALE SUMMARY (RANDOM LINES: 5x2 GRID) ---
# =========================================================================================
if '110m_NRI' in data_cache_rl:
    print(f"\n--- Generating Cross-Scale Summary Plot (1m Interval Random Lines mapped to 110m NRI Base) ---")
    c_data_rl = data_cache_rl['110m_NRI']
    
    fig7, axes7 = plt.subplots(nrows=5, ncols=2, figsize=(18, 18))
    master_lines7, master_labels7 = [], []

    def get_extra_curves_rl(metric_title):
        return {
            '10m_Grid': fit_params_rl['10m_Grid'].get(metric_title),
            '30m_Grid': fit_params_rl['30m_Grid'].get(metric_title)
        }

    summary_mae_label_rl = 'Mean Absolute Error (110m NRI; 10m & 30m not shown)'

    _, l, lbl = plot_error_convergence(axes7[0, 0], c_data_rl['points'], c_data_rl['bgr_mae'], None, 
                   'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', 
                   combined_fits=fit_results_rl, plot_secondary=False, extra_curves=get_extra_curves_rl('Bare Ground Percentage'), mae_label=summary_mae_label_rl, zoom_to_fit=True)
    master_lines7.extend(l); master_labels7.extend(lbl)
    
    _, l, lbl = plot_error_convergence(axes7[1, 0], c_data_rl['points'], c_data_rl['herb_mae'], None,  
                   'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', 
                   combined_fits=fit_results_rl, plot_secondary=False, extra_curves=get_extra_curves_rl('Herb Cover Percentage'), mae_label=summary_mae_label_rl, zoom_to_fit=True)
    master_lines7.extend(l); master_labels7.extend(lbl)

    _, l, lbl = plot_error_convergence(axes7[1, 1], c_data_rl['points'], c_data_rl['woody_mae'], None, 
                   'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', 
                   combined_fits=fit_results_rl, plot_secondary=False, extra_curves=get_extra_curves_rl('Woody Cover Percentage'), mae_label=summary_mae_label_rl, zoom_to_fit=True)
    master_lines7.extend(l); master_labels7.extend(lbl)
    
    _, l, lbl = plot_error_convergence(axes7[2, 0], c_data_rl['points'], c_data_rl['fetch_mae'], None, 
                   'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)', 
                   combined_fits=fit_results_rl, plot_secondary=False, extra_curves=get_extra_curves_rl('Mean Fetch'), mae_label=summary_mae_label_rl, zoom_to_fit=True)
    master_lines7.extend(l); master_labels7.extend(lbl)

    for i, cat in enumerate(gap_keys):
        r, c = gap_coords[i]
        cat_title = c_data_rl['gap_data'][cat]['title']
        _, l, lbl = plot_error_convergence(axes7[r, c], c_data_rl['lines'], c_data_rl['gap_data'][cat]['mae'], None, 
                     cat_title, 'Virtual Transect Length in Meters (Log Scale)', 'Absolute Error (pp)', 
                     combined_fits=fit_results_rl, plot_secondary=False, extra_curves=get_extra_curves_rl(cat_title), mae_label=summary_mae_label_rl, zoom_to_fit=True)
        master_lines7.extend(l); master_labels7.extend(lbl)

    build_master_legend(axes7[0, 1], master_lines7, master_labels7)

    fig7.suptitle('Cross-Scale Convergence Summary: 1m Interval Lines (110m NRI Base)', fontsize=24, fontweight='bold', y=0.98)
    fig7.tight_layout(rect=[0, 0.03, 1, 0.96], pad=2.5)  

    summary_img_path7 = os.path.join(out_folder, '110m_NRI_RandomLines_CrossScale_Summary.svg')
    plt.savefig(summary_img_path7, format='svg', dpi=300)
    plt.close() 
    print(f"Saved cross-scale summary figure to: {summary_img_path7}")


# =========================================================================================
# --- GENERATE SUBSET SUMMARY (RANDOM LINES: 5x2 GRID) ---
# =========================================================================================
rl_csv_path_110 = os.path.join(data_folder, 'SRER_NRI_Plots_110m_RandomLines.csv')
if os.path.exists(rl_csv_path_110) and '110m_NRI' in data_cache_rl:
    print(f"\n--- Generating Subset Summary Plot (1m Interval Random Lines, 110m NRI Base) ---")
    
    df_110_rl = pd.read_csv(rl_csv_path_110)
    
    bgr_masks = {
        '<17.5% BGR': df_110_rl['BGR_Exact'] < 17.5,
        '17.5-35% BGR': (df_110_rl['BGR_Exact'] >= 17.5) & (df_110_rl['BGR_Exact'] <= 35.0),
        '>35% BGR': df_110_rl['BGR_Exact'] > 35.0
    }
    
    hp_masks = {
        '<40% HP': df_110_rl['Herb_Pct_Exact'] < 40.0,
        '40-60% HP': (df_110_rl['Herb_Pct_Exact'] >= 40.0) & (df_110_rl['Herb_Pct_Exact'] <= 60.0),
        '>60% HP': df_110_rl['Herb_Pct_Exact'] > 60.0
    }
    
    wp_masks = {
        '<22.5% WP': df_110_rl['Woody_Pct_Exact'] < 22.5,
        '22.5-42.5% WP': (df_110_rl['Woody_Pct_Exact'] >= 22.5) & (df_110_rl['Woody_Pct_Exact'] <= 42.5),
        '>42.5% WP': df_110_rl['Woody_Pct_Exact'] > 42.5
    }
    
    c_points_rl = data_cache_rl['110m_NRI']['points']
    c_lines_rl = data_cache_rl['110m_NRI']['lines']
    
    def compute_mae_dict(masks, col_prefix, exact_col, x_vals):
        mae_dict = {}
        for s_name, mask in masks.items():
            sub_df = df_110_rl[mask]
            maes = []
            for x in x_vals:
                col = f'{col_prefix}{x}'
                if col in sub_df.columns and exact_col in sub_df.columns:
                    maes.append(np.abs(sub_df[col] - sub_df[exact_col]).mean())
                else:
                    maes.append(np.nan)
            mae_dict[s_name] = maes
        return mae_dict

    bgr_mae_dict = compute_mae_dict(bgr_masks, 'BGR_pt_', 'BGR_Exact', c_points_rl)
    herb_mae_dict = compute_mae_dict(hp_masks, 'Herb_Pct_pt_', 'Herb_Pct_Exact', c_points_rl)
    woody_mae_dict = compute_mae_dict(wp_masks, 'Woody_Pct_pt_', 'Woody_Pct_Exact', c_points_rl)
    fetch_mae_dict = compute_mae_dict(bgr_masks, 'Fetch_pt_', 'Fetch_Exact', c_points_rl)

    fig_sub8, axes_sub8 = plt.subplots(nrows=5, ncols=2, figsize=(18, 18))
    master_lines_sub8 = []
    
    l = plot_subset_convergence(axes_sub8[0, 0], c_points_rl, bgr_mae_dict, 'Bare Ground Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', target_slope=TARGET_SLOPE_COVER)
    master_lines_sub8.extend(l)
    
    l = plot_subset_convergence(axes_sub8[1, 0], c_points_rl, herb_mae_dict, 'Herb Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', target_slope=TARGET_SLOPE_COVER)
    master_lines_sub8.extend(l)
    
    l = plot_subset_convergence(axes_sub8[1, 1], c_points_rl, woody_mae_dict, 'Woody Cover Percentage', 'Number of Sampled Points (Log Scale)', 'Absolute Error (pp)', target_slope=TARGET_SLOPE_COVER)
    master_lines_sub8.extend(l)
    
    l = plot_subset_convergence(axes_sub8[2, 0], c_points_rl, fetch_mae_dict, 'Mean Fetch', 'Number of Sampled Points (Log Scale)', 'Absolute Error (m)', target_slope=TARGET_SLOPE_MF)
    master_lines_sub8.extend(l)
    
    for i, cat in enumerate(gap_keys):
        r, c = gap_coords[i]
        cat_title = gap_cats[cat]
        gap_mae_dict = compute_mae_dict(bgr_masks, f'{cat}_L_', f'{cat}_Exact', c_lines_rl)
        l = plot_subset_convergence(axes_sub8[r, c], c_lines_rl, gap_mae_dict, cat_title, 'Virtual Transect Length in Meters (Log Scale)', 'Absolute Error (pp)', target_slope=TARGET_SLOPE_CGF)
        master_lines_sub8.extend(l)

    # Deduplicate subset fit legend entries
    sub8_handles_dict = {}
    for line in master_lines_sub8:
        lbl = line.get_label()
        if lbl not in sub8_handles_dict:
            sub8_handles_dict[lbl] = line

    # Two stacked legend boxes in panel (0, 1) with clean vertical gap
    leg_ax_sub8 = axes_sub8[0, 1]
    leg_ax_sub8.axis('off')

    leg_sub8_main = leg_ax_sub8.legend(
        sub8_handles_dict.values(), sub8_handles_dict.keys(),
        loc='upper center', bbox_to_anchor=(0.5, 1.12),
        ncol=3, fontsize=13, frameon=True, borderpad=0.55,
        labelspacing=0.35, columnspacing=1.0, handletextpad=0.5,
        title="Metric Legend", title_fontsize=16
    )
    leg_ax_sub8.add_artist(leg_sub8_main)

    h_diamond_sub8, = leg_ax_sub8.plot(
        [], [], marker='D', markersize=9,
        markerfacecolor='white', markeredgecolor='black', markeredgewidth=1.8,
        linestyle='', label=TARGET_SLOPE_LEGEND_LABEL
    )
    leg_sub8_slope = leg_ax_sub8.legend(
        [h_diamond_sub8], [TARGET_SLOPE_LEGEND_LABEL],
        loc='lower center', bbox_to_anchor=(0.5, -0.30),
        ncol=1, fontsize=13.5, frameon=True, borderpad=0.55
    )
    leg_ax_sub8.add_artist(leg_sub8_slope)

    fig_sub8.suptitle('Cover Subset Error Convergence', fontsize=24, fontweight='bold', y=0.98)
    fig_sub8.tight_layout(rect=[0, 0.03, 1, 0.955], pad=0.6, h_pad=2.5, w_pad=2.5)

    subset_img_path8 = os.path.join(out_folder, '110m_NRI_RandomLines_Subset_Summary.svg')
    plt.savefig(subset_img_path8, format='svg', dpi=300)
    plt.close() 
    print(f"Saved subset summary figure 8 to: {subset_img_path8}")


# =========================================================================================
# --- GENERATE COMPACT 3x2 FIGURE: 110M TRANSECTS VS. POINTS + COMBINED CGF SUBPLOT ---
# =========================================================================================
def plot_110m_tp_compact_panel(ax, x_lines, y_lines, x_pts, y_pts, title, x_label, y_label, target_slope=None):
    """Plots 110 m landscape-scale empirical MAE datapoints and power-law fits for
    1 m randomized transects vs. spatially random points."""
    ax.set_title(title, fontsize=18, fontweight='bold')
    ax.set_xlabel(x_label, fontsize=16)
    ax.set_ylabel(y_label, color='black', fontsize=16)
    ax.tick_params(axis='y', labelsize=14, labelcolor='black')
    ax.tick_params(axis='x', labelsize=14)

    y_min_zoom, y_max_zoom = np.inf, -np.inf
    legend_handles, legend_labels = [], []
    eq_rows = []
    slope_markers = []

    series_specs = [
        (x_lines, y_lines, 'Transects', 'Randomized Transects (1 m Interval)', 'tab:blue', '-',  's'),
        (x_pts,   y_pts,   'Points',    'Randomized Points',                   'tab:red',  '--', 'o'),
    ]

    all_x_combined = set()
    for x_vals, mae_errs, short_lbl, full_lbl, color, ls, marker in series_specs:
        all_x_combined.update(x_vals)

        x_arr = np.array(x_vals, dtype=float)
        y_arr = np.array(mae_errs, dtype=float)
        valid_mask = ~np.isnan(y_arr) & ~np.isnan(x_arr)
        x_valid = x_arr[valid_mask]
        y_valid = y_arr[valid_mask]

        fit_mask = x_valid >= 5
        x_fit = x_valid[fit_mask]
        y_fit = y_valid[fit_mask]

        # Plot empirical MAE datapoints
        ax.plot(
            x_fit, y_fit, marker=marker, markersize=6, linestyle='',
            color=color, alpha=0.55
        )

        if len(y_fit) > 0:
            y_min_zoom = min(y_min_zoom, np.min(y_fit))
            y_max_zoom = max(y_max_zoom, np.max(y_fit))

        if len(x_fit) >= 3:
            try:
                p0 = [np.max(y_fit), 0.5, np.min(y_fit)]
                bounds = ([-np.inf, 0.01, -np.inf], [np.inf, 5.0, np.inf])
                params, _ = curve_fit(power_law, x_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
                a, b, c_param = params

                x_smooth = np.geomspace(np.min(x_fit), np.max(x_fit), 200)
                y_smooth = power_law(x_smooth, a, b, c_param)
                y_min_zoom = min(y_min_zoom, np.min(y_smooth))
                y_max_zoom = max(y_max_zoom, np.max(y_smooth))

                ax.plot(x_smooth, y_smooth, linestyle=ls, color=color, linewidth=2.2)

                pt_star = calc_target_slope_point(a, b, c_param, target_slope, np.min(x_fit), np.max(x_fit))
                if pt_star is not None:
                    x_star, y_star = pt_star
                    slope_markers.append((short_lbl, x_star, y_star, color))

                # Combined marker + line legend handle
                h_leg, = ax.plot(
                    [], [], linestyle=ls, marker=marker, markersize=6.5,
                    color=color, linewidth=2.2, label=full_lbl
                )
                legend_handles.append(h_leg)
                legend_labels.append(full_lbl)

                y_pred = power_law(x_fit, a, b, c_param)
                ss_res = np.sum((y_fit - y_pred) ** 2)
                ss_tot = np.sum((y_fit - np.mean(y_fit)) ** 2)
                r2 = 1 - (ss_res / ss_tot)

                r2_str = ">0.999" if r2 > 0.999 else f"{r2:.3f}"
                c_str = format_c_term(c_param)
                eq_rhs = fr'$y = {a:.2f}x^{{-{b:.2f}}} {c_str} \ (R^2 = {r2_str})$'
                eq_rows.append((short_lbl, color, eq_rhs))
            except Exception as e:
                print(f"Warning: Could not fit {short_lbl} curve for {title} - {e}")
                eq_rows.append((short_lbl, color, 'Fit Failed'))
        else:
            eq_rows.append((short_lbl, color, 'Not enough data'))

    ax.set_xscale('log')
    filtered_x_vals = sorted([x for x in all_x_combined if x >= 5])
    ax.set_xticks(filtered_x_vals)
    ax.set_xticklabels(
        [str(int(x)) if float(x).is_integer() else str(x) for x in filtered_x_vals],
        rotation=45
    )
    if filtered_x_vals:
        ax.set_xlim(left=min(filtered_x_vals) * 0.9, right=max(filtered_x_vals) * 1.1)

    ax.grid(True, which="major", ls="--", alpha=0.5)

    if y_min_zoom != np.inf and y_max_zoom != -np.inf:
        y_range = y_max_zoom - y_min_zoom
        if y_range == 0:
            y_range = y_max_zoom
        ax.set_ylim(max(0, y_min_zoom - y_range * 0.08), y_max_zoom + y_range * 0.16)

    # Plot target-slope diamond markers, vertical drop-lines, and labels
    if slope_markers:
        y_lo, _ = ax.get_ylim()
        for short_lbl, x_star, y_star, _ in slope_markers:
            ax.vlines(x_star, max(0, y_lo), y_star, colors='black', linestyles=':', linewidth=1.2, alpha=0.65, zorder=4)
            ax.plot(
                x_star, y_star, marker='D', markersize=8.5,
                markerfacecolor='white', markeredgecolor='black', markeredgewidth=1.8,
                linestyle='', zorder=6
            )
            print(f"  [Landscape-Average | {title} | {short_lbl}] x* = {x_star:.1f}, y(x*) = {y_star:.4f}")
            if short_lbl == 'Transects':
                offset_xy, ha, va = (7, 6), 'left', 'bottom'
            else:
                offset_xy, ha, va = (-8, 0), 'right', 'center'
            ax.annotate(
                f'{int(round(x_star))}',
                xy=(x_star, y_star), xycoords='data',
                xytext=offset_xy, textcoords='offset points',
                fontsize=12.5, fontweight='bold', color='black',
                ha=ha, va=va,
                bbox=dict(boxstyle='round,pad=0.12', facecolor='white', edgecolor='none', alpha=0.75),
                zorder=7
            )

    add_colored_eq_box(ax, eq_rows, fontsize=16.5, anchor=(0.97, 0.95), alpha=0.85)
    return legend_handles, legend_labels


def plot_110m_cgf_combined_panel(ax, x_lines, gap_data, gap_keys_list, target_slope=None):
    """Plots all five 110 m CGF gap-length bins (empirical MAE datapoints + power-law fits)
    inside a single subplot."""
    ax.set_title('Canopy Gap Fractions (All Gap Bins)', fontsize=18, fontweight='bold')
    ax.set_xlabel('Virtual Transect Length in Meters (Log Scale)', fontsize=16)
    ax.set_ylabel('Absolute Error (pp)', color='black', fontsize=16)
    ax.tick_params(axis='y', labelsize=14, labelcolor='black')
    ax.tick_params(axis='x', labelsize=14)

    # Color progression matched to Figures 3 & 8 across increasing gap sizes
    cgf_styles = {
        'Gap_0_24':    ('0-24 cm',    '#4c78a8', '-',               'o'),
        'Gap_25_50':   ('25-50 cm',   '#5f9ea0', '--',              's'),
        'Gap_51_100':  ('51-100 cm',  '#3cb371', '-.',              '^'),
        'Gap_101_200': ('101-200 cm', '#ff8c00', ':',               'D'),
        'Gap_gt_200':  ('>200 cm',    '#b22222', (0, (5, 2, 1, 2)), 'v'),
    }

    x_arr = np.array(x_lines, dtype=float)
    y_min_zoom, y_max_zoom = np.inf, -np.inf
    cgf_handles, cgf_labels = [], []
    eq_rows = []
    slope_markers = []

    for cat in gap_keys_list:
        short_lbl, color, ls, marker = cgf_styles[cat]
        y_arr = np.array(gap_data[cat]['mae'], dtype=float)
        valid_mask = ~np.isnan(y_arr) & ~np.isnan(x_arr)
        x_valid = x_arr[valid_mask]
        y_valid = y_arr[valid_mask]

        fit_mask = x_valid >= 5
        x_fit = x_valid[fit_mask]
        y_fit = y_valid[fit_mask]

        # Plot empirical MAE datapoints
        ax.plot(
            x_fit, y_fit, marker=marker, markersize=5.5, linestyle='',
            color=color, alpha=0.55
        )

        if len(y_fit) > 0:
            y_min_zoom = min(y_min_zoom, np.min(y_fit))
            y_max_zoom = max(y_max_zoom, np.max(y_fit))

        if len(x_fit) >= 3:
            try:
                p0 = [np.max(y_fit), 0.5, np.min(y_fit)]
                bounds = ([-np.inf, 0.01, -np.inf], [np.inf, 5.0, np.inf])
                params, _ = curve_fit(power_law, x_fit, y_fit, p0=p0, bounds=bounds, maxfev=10000)
                a, b, c_param = params

                x_smooth = np.geomspace(np.min(x_fit), np.max(x_fit), 200)
                y_smooth = power_law(x_smooth, a, b, c_param)
                y_min_zoom = min(y_min_zoom, np.min(y_smooth))
                y_max_zoom = max(y_max_zoom, np.max(y_smooth))

                ax.plot(x_smooth, y_smooth, linestyle=ls, color=color, linewidth=2.0)

                pt_star = calc_target_slope_point(a, b, c_param, target_slope, np.min(x_fit), np.max(x_fit))
                if pt_star is not None:
                    x_star, y_star = pt_star
                    slope_markers.append((short_lbl, x_star, y_star, color))

                # Combined marker + line legend handle
                h_leg, = ax.plot(
                    [], [], linestyle=ls, marker=marker, markersize=6,
                    color=color, linewidth=2.0, label=f'CGF {short_lbl}'
                )
                cgf_handles.append(h_leg)
                cgf_labels.append(f'CGF {short_lbl}')

                y_pred = power_law(x_fit, a, b, c_param)
                ss_res = np.sum((y_fit - y_pred) ** 2)
                ss_tot = np.sum((y_fit - np.mean(y_fit)) ** 2)
                r2 = 1 - (ss_res / ss_tot)

                r2_str = ">0.999" if r2 > 0.999 else f"{r2:.3f}"
                c_str = format_c_term(c_param)
                eq_rhs = fr'$y = {a:.2f}x^{{-{b:.2f}}} {c_str} \ (R^2 = {r2_str})$'
                eq_rows.append((short_lbl, color, eq_rhs))
            except Exception as e:
                print(f"Warning: Could not fit CGF {short_lbl} curve - {e}")
                eq_rows.append((short_lbl, color, 'Fit Failed'))
        else:
            eq_rows.append((short_lbl, color, 'Not enough data'))

    ax.set_xscale('log')
    filtered_x_vals = sorted([x for x in x_lines if x >= 5])
    ax.set_xticks(filtered_x_vals)
    ax.set_xticklabels(
        [str(int(x)) if float(x).is_integer() else str(x) for x in filtered_x_vals],
        rotation=45
    )
    if filtered_x_vals:
        ax.set_xlim(left=min(filtered_x_vals) * 0.9, right=max(filtered_x_vals) * 1.1)

    ax.grid(True, which="major", ls="--", alpha=0.5)

    if y_min_zoom != np.inf and y_max_zoom != -np.inf:
        y_range = y_max_zoom - y_min_zoom
        ax.set_ylim(max(0, y_min_zoom - y_range * 0.08), y_max_zoom + y_range * 0.68)

    # Plot target-slope diamond markers, drop-lines, and compact range bracket
    if slope_markers:
        y_lo, y_hi = ax.get_ylim()
        for short_lbl, x_star, y_star, _ in slope_markers:
            ax.vlines(x_star, max(0, y_lo), y_star, colors='black', linestyles=':', linewidth=1.0, alpha=0.5, zorder=4)
            ax.plot(
                x_star, y_star, marker='D', markersize=8.0,
                markerfacecolor='white', markeredgecolor='black', markeredgewidth=1.7,
                linestyle='', zorder=6
            )
            print(f"  [Landscape-Average | CGF {short_lbl}] x* = {x_star:.1f} m, y(x*) = {y_star:.4f}")

        min_x = min(m[1] for m in slope_markers)
        max_x = max(m[1] for m in slope_markers)
        max_y = max(m[2] for m in slope_markers)
        y_span = y_hi - y_lo
        y_brk = max_y + y_span * 0.065
        tick_h = y_span * 0.02

        ax.plot([min_x, min_x, max_x, max_x], [y_brk - tick_h, y_brk, y_brk, y_brk - tick_h],
                color='dimgray', linewidth=1.1, zorder=5)
        ax.text(
            np.sqrt(min_x * max_x), y_brk + y_span * 0.015,
            f'{int(round(min_x))}–{int(round(max_x))} m',
            fontsize=12.5, fontweight='bold', color='black',
            ha='center', va='bottom',
            bbox=dict(boxstyle='round,pad=0.12', facecolor='white', edgecolor='none', alpha=0.8),
            zorder=7
        )

    add_colored_eq_box(ax, eq_rows, fontsize=14.5, anchor=(0.97, 0.96), alpha=0.88)
    return cgf_handles, cgf_labels


if '110m_NRI' in data_cache and '110m_NRI' in data_cache_rl:
    print(f"\n--- Generating Compact 3x2 Summary Plot (110m Transects vs. Points + Combined CGF) ---")
    c_pts_110_cmp = data_cache['110m_NRI']
    c_rl_110_cmp = data_cache_rl['110m_NRI']

    fig_cmp, axes_cmp = plt.subplots(nrows=3, ncols=2, figsize=(16, 15))
    tp_handles_cmp, tp_labels_cmp = [], []

    compact_point_panels = [
        ((0, 0), 'bgr_mae',   'Bare Ground Percentage', 'Absolute Error (pp)', TARGET_SLOPE_COVER),
        ((0, 1), 'herb_mae',  'Herb Cover Percentage',  'Absolute Error (pp)', TARGET_SLOPE_COVER),
        ((1, 0), 'woody_mae', 'Woody Cover Percentage', 'Absolute Error (pp)', TARGET_SLOPE_COVER),
        ((1, 1), 'fetch_mae', 'Mean Fetch',             'Absolute Error (m)',  TARGET_SLOPE_MF),
    ]

    for (r, c), key, title, y_lbl, t_slope in compact_point_panels:
        h, lbl = plot_110m_tp_compact_panel(
            axes_cmp[r, c],
            c_rl_110_cmp['points'], c_rl_110_cmp[key],
            c_pts_110_cmp['points'], c_pts_110_cmp[key],
            title, 'Number of Sampled Points (Log Scale)', y_lbl,
            target_slope=t_slope
        )
        tp_handles_cmp.extend(h)
        tp_labels_cmp.extend(lbl)

    # Combined Canopy Gap Fraction subplot at bottom-left
    cgf_handles_cmp, cgf_labels_cmp = plot_110m_cgf_combined_panel(
        axes_cmp[2, 0], c_rl_110_cmp['lines'], c_rl_110_cmp['gap_data'], gap_keys,
        target_slope=TARGET_SLOPE_CGF
    )

    # Deduplicate Cover & Mean Fetch legend entries
    tp_dict_cmp = {}
    for h, l in zip(tp_handles_cmp, tp_labels_cmp):
        if l not in tp_dict_cmp:
            tp_dict_cmp[l] = h

    # Three stacked legend boxes in bottom-right panel (2, 1) with equal vertical padding
    leg_ax_cmp = axes_cmp[2, 1]
    leg_ax_cmp.axis('off')

    leg_tp = leg_ax_cmp.legend(
        tp_dict_cmp.values(), tp_dict_cmp.keys(),
        loc='upper center', bbox_to_anchor=(0.5, 1.07),
        ncol=1, fontsize=15.5, frameon=True, borderpad=0.55, borderaxespad=0.0,
        title='Cover & Mean Fetch', title_fontsize=17
    )
    leg_ax_cmp.add_artist(leg_tp)

    leg_cgf = leg_ax_cmp.legend(
        cgf_handles_cmp, cgf_labels_cmp,
        loc='upper center', bbox_to_anchor=(0.5, 0.50),
        ncol=2, fontsize=15, frameon=True, borderpad=0.55, borderaxespad=0.0,
        title='Canopy Gap Fractions (5 cm Interval)', title_fontsize=17
    )
    leg_ax_cmp.add_artist(leg_cgf)

    h_diamond_cmp, = leg_ax_cmp.plot(
        [], [], marker='D', markersize=9,
        markerfacecolor='white', markeredgecolor='black', markeredgewidth=1.8,
        linestyle='', label=TARGET_SLOPE_LEGEND_LABEL
    )
    leg_slope = leg_ax_cmp.legend(
        [h_diamond_cmp], [TARGET_SLOPE_LEGEND_LABEL],
        loc='lower center', bbox_to_anchor=(0.5, -0.12),
        ncol=1, fontsize=14.5, frameon=True, borderpad=0.55, borderaxespad=0.0
    )
    leg_ax_cmp.add_artist(leg_slope)

    fig_cmp.suptitle(
        'Landscape-Average Error Convergence:\nRandomized Transects and Random Point Sampling',
        fontsize=21, fontweight='bold', y=0.985
    )
    fig_cmp.tight_layout(rect=[0, 0.01, 1, 0.96], pad=0.4, h_pad=2.0, w_pad=2.0)

    # Measure rendered legend frame extents and equalize vertical padding between boxes
    fig_cmp.canvas.draw()
    renderer_cmp = fig_cmp.canvas.get_renderer()
    inv_leg_ax = leg_ax_cmp.transAxes.inverted()

    b_tp = leg_tp.get_frame().get_window_extent(renderer_cmp).transformed(inv_leg_ax)
    b_cgf = leg_cgf.get_frame().get_window_extent(renderer_cmp).transformed(inv_leg_ax)
    b_slope = leg_slope.get_frame().get_window_extent(renderer_cmp).transformed(inv_leg_ax)

    equal_gap = ((b_tp.y1 - b_slope.y0) - (b_tp.height + b_cgf.height + b_slope.height)) / 2.0
    leg_cgf.set_bbox_to_anchor((0.5, b_tp.y0 - equal_gap), transform=leg_ax_cmp.transAxes)

    cmp_img_path = os.path.join(out_folder, '110m_Circular_Transects_vs_Points_CompactCGF.svg')
    plt.savefig(cmp_img_path, format='svg', dpi=300)
    plt.close(fig_cmp)
    print(f"Saved compact 3x2 Transects vs. Points + Combined CGF figure to: {cmp_img_path}")

print("\nAll 12 comprehensive plots successfully generated!")
