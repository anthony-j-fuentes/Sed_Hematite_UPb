"""
geochron_plotting.py

Helper functions for the sedimentary hematite U-Pb geochronology plots.

Typical use in the notebook:

    import geochron_plotting as gp

    gp.set_plot_style()
    lra_hi, lra_lo = gp.hilo_split(lr_fp)
    fig = gp.create_comparison_figure(all_data,
                                      colors=gp.GROUP_COLORS,
                                      markers=gp.GROUP_MARKERS,
                                      total_counts=tot_grains,
                                      thresholds=thrsh)
"""

import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
from scipy.stats import linregress, pearsonr, spearmanr


# =============================================================================
# Constants: colors, markers, and geologic event ages (max, min) in Ma
# =============================================================================

# Marker colors / shapes for each section
GROUP_COLORS = {'LRa': '#c51b8a', 'BRe': '#d95f02', 'BRc': '#756bb1'}
GROUP_MARKERS = {'LRa': 'h', 'BRe': 'd', 'BRc': 'o'}

# Colors used for background event spans
EVENT_COLORS = {
    'freda': '#db816a',   # Freda formation
    'bif':   '#636363',   # Iron formation
    'trg':   '#f7fcb9',   # Transgressions
    'frly':  '#fdae6b',   # Farley dates
    'jk':    '#2c7fb8',
    'grn':   '#7fcdbb',   # Grenville
    'penok': '#91bfdb',   # Penokean
    'matz':  '#7fbf7b',   # Mazatzal
    'barb':  '#c994c7',   # Baraboo
    'elz':   '#dd1c77',   # Elzeverian
    'shaw':  '#feb24c',   # Shawinigan
    'mcr':   '#375c8d',   # Midcontinent Rift
    'snw':   '#ece7f2',
}

# Event ages as [max, min]
EVENT_AGES = {
    # Orogenic and magmatic events
    'penok': [1890, 1830],
    'yav': [1750, 1720],
    'matz': [1650, 1600],
    'baraboo': [1470, 1420],
    'elzev': [1250, 1220],
    'shawin': [1190, 1160],
    'grenville': [1080, 980],
    'mcr_volcanism': [1110, 1085],
    # Paleoproterozoic / Archean BIF
    'bif': [1890, 1850],
    'abif': [2722, 2689],
    # Snowball
    'sturt': [717, 660],
    'marin': [640, 635],
    # Iron ore
    'fe_grab': [486, 437.4],
    'jk23': [549, 515],
    'jk25': [603, 563],
    # Farley and McKeon
    'ne_01': [813, 731],
    'he_01': [613, 551],
    'ne_02': [467, 439],
    'he_02': [346, 326],
    # Depositional events
    'freda': [1080, 1032],
    'sauk': [530, 500],
    'tpcn': [460, 420],
}


def set_plot_style():
    """Apply the matplotlib rcParams used for all figures (call once)."""
    plt.rcParams['pdf.fonttype'] = 42
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = 12


# =============================================================================
# Data helpers
# =============================================================================

def hilo_split(filepath):
    """Read the '*hi_pass.csv' and '*low_pass.csv' files in a directory.

    Returns
    -------
    (high, low) : tuple of DataFrames
    """
    high = low = None
    for file in os.listdir(filepath):
        if file.endswith('hi_pass.csv'):
            high = pd.read_csv(os.path.join(filepath, file))
        elif file.endswith('low_pass.csv'):
            low = pd.read_csv(os.path.join(filepath, file))

    if high is None or low is None:
        raise FileNotFoundError(
            f"Could not find both 'hi_pass.csv' and 'low_pass.csv' in {filepath}")
    return high, low


def add_rank(data):
    """Sort by age (descending) and add an evenly spaced 'rank' column (0-50).

    Returns a new DataFrame; the input is not modified.
    """
    data = data.sort_values('age', ascending=False).copy()
    data['rank'] = np.linspace(0, 50, len(data))
    return data


def text_so(file_path, keys):
    """Read one file per key (first filename containing the key) and rank it.

    Returns
    -------
    dict : {key: ranked DataFrame}
    """
    data_dict = {}
    all_files = os.listdir(file_path)

    for key in keys:
        match = next((f for f in all_files if key in f), None)
        if match:
            df = pd.read_csv(os.path.join(file_path, match))
            data_dict[key] = add_rank(df)
        else:
            print(f"Warning: No file found containing '{key}'")

    return data_dict


def comp_filt(df_hi, df_lo, ti_grains, hem_grains):
    """Split hi/lo pass ages into hematite and titanohematite groups.

    Returns
    -------
    (hem_hi, hem_lo, ti_hi, ti_lo) : tuple of ranked DataFrames
    """
    def _subset(df, grains):
        return add_rank(df[df['sample'].isin(grains['Grain'])])

    ti_hi = _subset(df_hi, ti_grains)
    ti_lo = _subset(df_lo, ti_grains)
    hem_hi = _subset(df_hi, hem_grains)
    hem_lo = _subset(df_lo, hem_grains)

    return hem_hi, hem_lo, ti_hi, ti_lo


# =============================================================================
# Shared plotting pieces
# =============================================================================

def add_geology_background(ax, include_labels=False,
                           events=EVENT_AGES, colors=EVENT_COLORS):
    """Add the standard geologic background spans to an axis."""

    def lbl(text):
        return text if include_labels else None

    kw = {'ymin': 0, 'ymax': 1, 'alpha': 0.5, 'edgecolor': 'black',
          'zorder': 0, 'rasterized': True}

    # --- Gogebic ore (Farley) ---
    ax.axvspan(*events['ne_01'], color=colors['frly'], hatch='XX', **kw)
    ax.axvspan(*events['he_01'], color=colors['frly'], hatch='XX', **kw)
    ax.axvspan(*events['ne_02'], color=colors['frly'], hatch='XX',
               label=lbl('Gogebic \nHematite Ore'), **kw)
    ax.axvspan(*events['he_02'], color=colors['frly'], hatch='XX', **kw)

    # --- Negaunee ore (Jknob) ---
    ax.axvspan(*events['fe_grab'], color=colors['jk'], hatch='XX',
               label=lbl('Negaunee \nHematite Ore'), **kw)
    ax.axvspan(*events['jk23'], color=colors['jk'], hatch='XX', **kw)
    ax.axvspan(*events['jk25'], color=colors['jk'], hatch='XX', **kw)

    # --- Freda Formation ---
    ax.axvspan(*events['freda'], color=colors['freda'], hatch='oo',
               label=lbl('Freda Formation \nDeposition'), **kw)

    # --- Midcontinent Rift ---
    ax.axvspan(*events['mcr_volcanism'], color=colors['mcr'], hatch='//',
               label=lbl('Midcontinent \nRift'), **kw)

    # --- Iron formation ---
    ax.axvspan(*events['bif'], color=colors['bif'], hatch='o-',
               label=lbl('Iron Formation \nDeposition.'), **kw)
    ax.axvspan(*events['abif'], color=colors['bif'], hatch='o-', **kw)


def _format_age_axis(ax, xlim=(0, 4300), xtick_int=500):
    """Shared x-axis formatting for the age-rank panels."""
    ax.set_xlim(xlim)
    ax.set_xticks(np.arange(xlim[0], xlim[1], xtick_int))
    ax.xaxis.set_minor_locator(AutoMinorLocator(4))
    ax.tick_params(which='major', length=7, width=1.5, labelsize=16)
    ax.tick_params(which='minor', length=4, width=1, bottom=True)

    ax.get_yaxis().set_visible(False)
    for spine in ('top', 'right', 'left'):
        ax.spines[spine].set_visible(False)
    ax.invert_xaxis()


def _plot_ranked_ages(ax, df, color, marker, max_rank=60):
    """Plot age +/- CI vs rank; returns the number of points plotted."""
    if df is None or df.empty:
        return 0

    df_clean = df[df['rank'] <= max_rank]
    if not df_clean.empty:
        ax.errorbar(df_clean['age'], df_clean['rank'], xerr=df_clean['ci'],
                    marker=marker, mfc=color, ecolor=color,
                    markeredgecolor='black', ls='')
    return len(df_clean)


# =============================================================================
# Age-rank figures
# =============================================================================

def plot_dataset(ax, data, name, filter_type, colors, markers, total_counts,
                 thresholds, show_legend=False, show_spread_label=False):
    """Plot a single age-rank panel with geologic background.

    Parameters
    ----------
    name : str
        Group key ('LRa', 'BRe', 'BRc') used to look up color/marker/total.
    filter_type : str
        'low' or 'high'; selects the spread threshold shown in the label.
    colors, markers : dict
        Keyed by group name.
    total_counts : dict or None
        Keyed by group name; if None the label reads 'n= X' with no total.
    thresholds : dict
        {'low': value, 'high': value}
    """
    add_geology_background(ax, include_labels=show_legend)

    color = colors[name]
    marker = markers[name]
    total = total_counts.get(name) if total_counts else None
    threshold_val = thresholds[filter_type]

    ax.errorbar(data['age'], data['rank'], xerr=data['ci'],
                marker=marker, mfc=color, ecolor=color,
                markeredgecolor='black', ls='')

    n_text = f'n= {len(data)}' if total is None else f'n= {len(data)}/{total}'
    ax.text(3300, 50, n_text, fontname='Arial', fontsize=16)

    if show_spread_label:
        label_text = f'$^{{207}}$Pb/$^{{206}}$Pb \nSpread >{threshold_val}'
        ax.text(4200, 30, label_text, fontname='Arial', fontsize=16,
                fontweight='semibold')

    _format_age_axis(ax, xlim=(0, 4300), xtick_int=500)
    ax.set_xlabel('Age (Ma)', fontsize=16)
    ax.set_title(name, fontsize=20)

    if show_legend:
        leg = ax.legend(fancybox=False, framealpha=1, edgecolor='k',
                        fontsize=12, loc=(0, 0.1))
        leg.set_rasterized(True)


def create_summary_figure(data_dict, filter_type, colors, markers,
                          total_counts, thresholds):
    """3-panel (LRa, BRe, BRc) age-rank figure for one filter.

    Parameters
    ----------
    data_dict : dict
        Keys like 'lra_high', 'lra_low', 'bre_high', ...
    filter_type : str
        'high' or 'low'.
    """
    fig, axes = plt.subplots(nrows=3, ncols=1, figsize=(8.5, 10))

    for i, name in enumerate(['LRa', 'BRe', 'BRc']):
        dataset = data_dict[f"{name.lower()}_{filter_type}"]
        plot_dataset(axes[i], dataset, name, filter_type,
                     colors=colors, markers=markers,
                     total_counts=total_counts, thresholds=thresholds,
                     show_spread_label=(i == 0),
                     show_legend=(i == 2))
    return fig


def create_comparison_figure(data_dict, colors, markers, total_counts,
                             thresholds):
    """3x2 figure: low-threshold (A, left) vs high-threshold (B, right).

    The legend appears only on the bottom-left panel, the spread label on the
    top row, and bold circled A/B labels on the top of each column.
    """
    fig, axes = plt.subplots(nrows=3, ncols=2, figsize=(18, 10))

    filters = ['low', 'high']
    column_labels = ['A', 'B']

    for row_idx, name in enumerate(['LRa', 'BRe', 'BRc']):
        for col_idx, filter_type in enumerate(filters):
            ax = axes[row_idx, col_idx]
            data = data_dict[f"{name.lower()}_{filter_type}"]

            is_top_row = (row_idx == 0)
            is_bottom_left = (row_idx == 2 and col_idx == 0)

            plot_dataset(ax, data, name, filter_type,
                         colors=colors, markers=markers,
                         total_counts=total_counts, thresholds=thresholds,
                         show_spread_label=is_top_row,
                         show_legend=is_bottom_left)

            if is_top_row:
                ax.text(0.02, 1.1, column_labels[col_idx],
                        transform=ax.transAxes, fontsize=20,
                        fontweight='bold', va='top', ha='left',
                        bbox=dict(boxstyle='circle,pad=0.2', fc='white',
                                  ec='black', alpha=1.0))

    fig.tight_layout()
    return fig


def _prec_comp_single(up_data, low_data, prec_thrsh, name, colors, markers,
                     total_counts, thresholds, figsize, label_fmt):
    """Build the 2x2 precision-comparison figure for one section."""
    fig, axes = plt.subplots(nrows=2, ncols=2, figsize=figsize)

    rows = [(up_data, prec_thrsh[0]), (low_data, prec_thrsh[1])]
    filters = ['low', 'high']

    for row_idx, (data_dict, prec) in enumerate(rows):
        for col_idx, filter_type in enumerate(filters):
            ax = axes[row_idx, col_idx]
            data = data_dict[f"{name.lower()}_{filter_type}"]

            plot_dataset(ax, data, name, filter_type,
                         colors=colors, markers=markers,
                         total_counts=total_counts, thresholds=thresholds,
                         show_spread_label=(row_idx == 0),
                         show_legend=(row_idx == 1 and col_idx == 0))

            # Same section on every panel, so only title the top row
            if row_idx > 0:
                ax.set_title('')

            # Precision cutoff label, upper-left panel of each row
            if col_idx == 0:
                ax.text(0.02, 1.1, label_fmt.format(prec),
                        transform=ax.transAxes, fontsize=18,
                        fontweight='bold', va='top', ha='left',
                        bbox=dict(boxstyle='round,pad=0.3', fc='white',
                                  ec='black', alpha=1.0))

    fig.tight_layout()
    return fig


def prec_comp_fig(up_data, low_data, prec_thrsh, thresholds, name=None,
                  colors=None, markers=None, total_counts=None,
                  figsize=(18, 9), label_fmt='CI/Age \u2264 {}'):
    """2x2 age-rank figure(s) comparing two CI/Age (precision) cutoffs.

    Rows are the two precision datasets (upper row = ``up_data``, lower row =
    ``low_data``); columns are the low (left) and high (right) Pb/Pb spread
    thresholds. The precision cutoff for each row is labeled above the
    left-hand panel of that row.

    Parameters
    ----------
    up_data, low_data : dict
        Ranked data keyed like ``create_comparison_figure``'s input
        ('lra_low', 'lra_high', 'bre_low', ...), filtered at the CI/Age cutoff
        for the upper and lower row respectively.
    prec_thrsh : tuple
        (upper_row_cutoff, lower_row_cutoff), e.g. (0.5, 0.15).
    thresholds : dict
        {'low': value, 'high': value} Pb/Pb spread thresholds.
    name : str or None
        'LRa', 'BRe' or 'BRc' for a single section. If None (default), one
        figure is made for each section.
    colors, markers : dict or None
        Keyed by section name; default to GROUP_COLORS / GROUP_MARKERS.
    total_counts : dict or None
        Keyed by section name. If None the panel labels read 'n= X' instead
        of 'n= X/total'.
    label_fmt : str
        Format string for the row label; ``{}`` is replaced by the cutoff.

    Returns
    -------
    Figure if ``name`` is given, otherwise a dict {section name: Figure}.
    """
    if len(prec_thrsh) != 2:
        raise ValueError("prec_thrsh must be a (upper, lower) tuple")

    colors = GROUP_COLORS if colors is None else colors
    markers = GROUP_MARKERS if markers is None else markers

    def build(group):
        return _prec_comp_single(up_data, low_data, prec_thrsh, group,
                                 colors, markers, total_counts, thresholds,
                                 figsize, label_fmt)

    if name is not None:
        return build(name)
    return {group: build(group) for group in ['LRa', 'BRe', 'BRc']}


# =============================================================================
# Texture and composition grids
# =============================================================================

def plot_texture_grid(all_txt, thresholds, colors, markers, total_counts,
                      filter_mode='low', figsize=(28, 12),
                      xlim=(0, 4300), xtick_int=1000):
    """3x5 grid of age-rank plots: sections (rows) x textures (columns)."""
    groups = ['LRa', 'BRe', 'BRc']
    textures = ['if', 'eh', 'mh', 'm', 'fh']
    header_labels = {'if': 'Iron Formation', 'eh': 'Exsolved',
                     'mh': 'Micaceous', 'm': 'Massive', 'fh': 'Fibrous'}

    suffix = '_low' if filter_mode == 'low' else '_hi'
    current_threshold = thresholds[filter_mode]

    fig, axes = plt.subplots(nrows=3, ncols=5, figsize=figsize)

    for row_idx, group in enumerate(groups):
        denom = total_counts.get(group, '?')

        for col_idx, tex in enumerate(textures):
            ax = axes[row_idx, col_idx]
            is_legend_plot = (row_idx == 2 and col_idx == 0)

            add_geology_background(ax, include_labels=is_legend_plot)

            df = all_txt.get(group, {}).get(f"{tex}{suffix}", None)
            n_count = _plot_ranked_ages(ax, df, colors[group], markers[group])

            _format_age_axis(ax, xlim=xlim, xtick_int=xtick_int)
            ax.set_ylim(-10, 60)

            ax.text(3800, 50, f'n= {n_count}/{denom}',
                    fontname='Arial', fontsize=16)

            # Pb/Pb spread label (top-left panel only)
            if row_idx == 0 and col_idx == 0:
                spread_label = (f'$^{{207}}$Pb/$^{{206}}$Pb '
                                f'\nSpread >{current_threshold}')
                ax.text(-0.05, 0.80, spread_label, transform=ax.transAxes,
                        fontname='Arial', fontsize=24, ha='right',
                        va='center', fontweight='semibold')

            # Row labels (first column)
            if col_idx == 0:
                label_y = 40.0 if group == 'BRc' else 25.0
                ax.text(xlim[1] + 100, label_y, group, fontsize=24,
                        fontweight='semibold', va='center', ha='left')

            # Column headers (top row)
            if row_idx == 0:
                ax.text(xlim[1] / 2.5, 65, header_labels[tex], fontsize=24,
                        fontweight='semibold', va='center', ha='left')

            if row_idx == 2:
                ax.set_xlabel('Age (Ma)', fontsize=16)

            if is_legend_plot:
                leg = ax.legend(fancybox=False, framealpha=1, edgecolor='k',
                                loc=(-0.7, 0.1), fontsize=14)
                leg.set_rasterized(True)

    fig.tight_layout()
    return fig


def comp_plot(all_hem, all_ti, thresholds, colors, markers, total_counts,
              filter_mode='low', figsize=(14, 12),
              xlim=(0, 4300), xtick_int=1000):
    """3x2 grid comparing hematite (left) and titanohematite (right) ages."""
    groups = ['LRa', 'BRe', 'BRc']
    suffix = '_lo' if filter_mode == 'low' else '_hi'
    current_threshold = thresholds.get(filter_mode, '?')

    cols_config = [(all_hem, "Hematite"), (all_ti, "Titanohematite")]

    fig, axes = plt.subplots(nrows=3, ncols=2, figsize=figsize)

    for row_idx, group in enumerate(groups):
        denom = total_counts.get(group, '?')

        for col_idx, (data_dict, col_title) in enumerate(cols_config):
            ax = axes[row_idx, col_idx]
            is_legend_plot = (row_idx == 2 and col_idx == 0)

            add_geology_background(ax, include_labels=is_legend_plot)

            df = data_dict.get(f"{group}{suffix}", None)
            n_count = _plot_ranked_ages(ax, df,
                                        colors.get(group, 'black'),
                                        markers.get(group, 'o'))

            _format_age_axis(ax, xlim=xlim, xtick_int=xtick_int)
            ax.set_ylim(-10, 60)

            ax.text(3800, 50, f'n= {n_count}/{denom}',
                    fontname='Arial', fontsize=16)

            if col_idx == 0:
                label_y = 40.0 if group == 'BRc' else 25.0
                ax.text(xlim[1] + 100, label_y, group, fontsize=24,
                        fontweight='semibold', va='center', ha='left')

            if row_idx == 0:
                ax.text(xlim[1] / 2.5, 65, col_title, fontsize=24,
                        fontweight='semibold', va='center', ha='left')

            if row_idx == 0 and col_idx == 0:
                spread_label = (f'$^{{207}}$Pb/$^{{206}}$Pb '
                                f'\nSpread >{current_threshold}')
                ax.text(-0.05, 0.80, spread_label, transform=ax.transAxes,
                        fontname='Arial', fontsize=24, ha='right',
                        va='center', fontweight='semibold')

            if row_idx == 2:
                ax.set_xlabel('Age (Ma)', fontsize=16)

            if is_legend_plot:
                leg = ax.legend(fancybox=False, framealpha=1, edgecolor='k',
                                loc=(-0.7, 0.1), fontsize=14)
                leg.set_rasterized(True)

    fig.tight_layout()
    return fig


# =============================================================================
# Age vs. chemistry regressions
# =============================================================================

def plot_chem_regression(ax, x, y, title="", x_label="", y_label="",
                         title_font_dict=None, axis_font_dict=None,
                         line_style_dict=None, marker_kwargs=None,
                         annot_loc=(0.05, 0.85)):
    """Scatter + linear fit, annotated with Pearson R and Spearman rho.

    Parameters
    ----------
    marker_kwargs : dict
        Scatter styling (c, marker, s, alpha, ...).
    """
    if title_font_dict is None:
        title_font_dict = {'fontsize': 14, 'fontweight': 'bold',
                           'fontname': 'Arial'}
    if axis_font_dict is None:
        axis_font_dict = {'fontsize': 12, 'fontname': 'Arial'}
    if line_style_dict is None:
        line_style_dict = {'color': 'k', 'linestyle': '-', 'linewidth': 1.5}
    if marker_kwargs is None:
        marker_kwargs = {'c': 'grey', 'marker': 'o', 's': 50,
                         'edgecolors': 'k', 'alpha': 0.8}

    df_temp = pd.DataFrame({'x': x, 'y': y}).dropna()
    x_clean, y_clean = df_temp['x'], df_temp['y']

    if len(x_clean) > 1:
        slope, intercept, *_ = linregress(x_clean, y_clean)
        line_x = np.array([x_clean.min(), x_clean.max()])
        ax.plot(line_x, slope * line_x + intercept, **line_style_dict)

        pearson_r, _ = pearsonr(x_clean, y_clean)
        spearman_rho, _ = spearmanr(x_clean, y_clean)

        stats_text = f"$R = {pearson_r:.2f}$\n$\\rho = {spearman_rho:.3f}$"
        ax.text(annot_loc[0], annot_loc[1], stats_text,
                transform=ax.transAxes, fontsize=12, fontweight='bold',
                bbox=dict(facecolor='white', alpha=0.0, edgecolor='none'))

    ax.scatter(x_clean, y_clean, **marker_kwargs)

    if title:
        ax.set_title(title, **title_font_dict)
    ax.set_xlabel(x_label, **axis_font_dict)
    ax.set_ylabel(y_label, **axis_font_dict)

    ax.tick_params(axis='both', which='major', length=7, width=1.5,
                   labelsize=axis_font_dict.get('fontsize', 12))
    ax.tick_params(axis='both', which='minor', length=4, width=1)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.grid(True, linestyle='--', alpha=0.5)


def plot_chem_grid(fe_low, fe_high, ti_low, ti_high, thresholds,
                   fe_marker_style=None, ti_marker_style=None,
                   figsize=(12, 12), title_font=None, axis_font=None):
    """2x2 grid of age-vs-Fe and age-vs-Ti regressions (low row, high row).

    Parameters
    ----------
    thresholds : dict
        Must contain 'low' and 'high' (e.g. {'low': 0.015, 'high': 0.04}).
    """
    if fe_marker_style is None:
        fe_marker_style = {'c': 'grey', 'marker': 'h', 's': 60,
                           'edgecolors': 'k', 'alpha': 0.8}
    if ti_marker_style is None:
        ti_marker_style = {'c': 'purple', 'marker': 'o', 's': 60,
                           'edgecolors': 'k', 'alpha': 0.8}

    fig, axes = plt.subplots(nrows=2, ncols=2, figsize=figsize)

    rows_config = [(0, fe_low, ti_low, 'low'),
                   (1, fe_high, ti_high, 'high')]

    for row_idx, fe_data, ti_data, thresh_key in rows_config:

        ax_fe = axes[row_idx, 0]
        plot_chem_regression(
            ax_fe, x=fe_data['Fe'] * 100, y=fe_data['age'],
            title="Age vs Fe" if row_idx == 0 else "",
            x_label='Fe (Atomic %)', y_label='Age (Ma)',
            title_font_dict=title_font, axis_font_dict=axis_font,
            marker_kwargs=fe_marker_style)

        ax_ti = axes[row_idx, 1]
        plot_chem_regression(
            ax_ti, x=ti_data['Ti'] * 100, y=ti_data['age'],
            title="Age vs Ti" if row_idx == 0 else "",
            x_label='Ti (Atomic %)', y_label='Age (Ma)',
            title_font_dict=title_font, axis_font_dict=axis_font,
            marker_kwargs=ti_marker_style)

        thresh_val = thresholds.get(thresh_key, '?')
        label_text = f"$^{{207}}$Pb/$^{{206}}$Pb\nSpread >{thresh_val}"
        ax_fe.text(-0.25, 0.5, label_text, transform=ax_fe.transAxes,
                   fontsize=16, fontweight='bold', va='center', ha='right')

    fig.tight_layout()
    return fig