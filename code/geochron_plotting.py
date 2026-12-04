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
            high = _read_csv_or_empty(os.path.join(filepath, file))
        elif file.endswith('low_pass.csv'):
            low = _read_csv_or_empty(os.path.join(filepath, file))

    if high is None or low is None:
        raise FileNotFoundError(
            f"Could not find both 'hi_pass.csv' and 'low_pass.csv' in {filepath}")
    return high, low


def _empty_ranked():
    """An empty DataFrame with the columns the plot functions expect."""
    return pd.DataFrame({'age': pd.Series(dtype=float),
                         'ci': pd.Series(dtype=float),
                         'rank': pd.Series(dtype=float)})


def _read_csv_or_empty(path):
    """read_csv that returns an empty DataFrame for a zero-byte file."""
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def add_rank(data):
    """Sort by age (descending) and add an evenly spaced 'rank' column (0-50).

    Empty input (no rows, or no columns at all) is fine: it returns an empty
    DataFrame that still has 'age', 'ci' and 'rank' columns, so downstream
    plots draw an empty panel instead of raising.

    Returns a new DataFrame; the input is not modified.
    """
    data = data.copy()
    if data.empty:
        for col in ('age', 'ci', 'rank'):
            if col not in data.columns:
                data[col] = pd.Series(dtype=float)
        return data

    data = data.sort_values('age', ascending=False)
    data['rank'] = np.linspace(0, 50, len(data))
    return data


def text_so(file_path, keys):
    """Read one file per key (first filename containing the key) and rank it.

    A key with no matching file, or whose file is empty, still gets an entry
    (an empty ranked DataFrame) so the corresponding plot panel is drawn with
    no points.

    Returns
    -------
    dict : {key: ranked DataFrame}
    """
    data_dict = {}
    all_files = os.listdir(file_path)

    for key in keys:
        match = next((f for f in all_files if key in f), None)
        if match:
            df = _read_csv_or_empty(os.path.join(file_path, match))
            data_dict[key] = add_rank(df)
        else:
            print(f"Warning: No file found containing '{key}'; using empty data")
            data_dict[key] = _empty_ranked()

    return data_dict


def comp_filt(df_hi, df_lo, ti_grains, hem_grains):
    """Split hi/lo pass ages into hematite and titanohematite groups.

    Returns
    -------
    (hem_hi, hem_lo, ti_hi, ti_lo) : tuple of ranked DataFrames
    """
    def _subset(df, grains):
        if 'sample' not in df.columns or 'Grain' not in grains.columns:
            return add_rank(pd.DataFrame())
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

    # With no points matplotlib falls back to a 0-1 y-range, which would put
    # the n= and spread labels off the panel; use the usual rank range instead.
    if data.empty:
        ax.set_ylim(-2.5, 52.5)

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


def _prec_comp_single(data_list, prec_labels, name, colors, markers,
                     total_counts, thresholds, figsize, label_fmt):
    """Build the n x 2 precision-comparison figure for one section."""
    n_rows = len(data_list)
    if figsize is None:
        figsize = (18, 4.5 * n_rows)

    fig, axes = plt.subplots(nrows=n_rows, ncols=2, figsize=figsize,
                             squeeze=False)
    filters = ['low', 'high']

    for row_idx, (data_dict, prec) in enumerate(zip(data_list, prec_labels)):
        for col_idx, filter_type in enumerate(filters):
            ax = axes[row_idx, col_idx]
            data = data_dict[f"{name.lower()}_{filter_type}"]

            plot_dataset(ax, data, name, filter_type,
                         colors=colors, markers=markers,
                         total_counts=total_counts, thresholds=thresholds,
                         show_spread_label=(row_idx == 0),
                         show_legend=(row_idx == n_rows - 1 and col_idx == 0))

            # Same section on every panel, so only title the top row
            if row_idx > 0:
                ax.set_title('')

            # Precision cutoff label, above the left panel of each row
            if col_idx == 0:
                ax.text(0.02, 1.1, label_fmt.format(prec),
                        transform=ax.transAxes, fontsize=18,
                        fontweight='bold', va='top', ha='left',
                        bbox=dict(boxstyle='round,pad=0.3', fc='white',
                                  ec='black', alpha=1.0))

    fig.tight_layout()
    return fig


def prec_comp_fig(data_list, prec_labels, thresholds, name=None,
                  colors=None, markers=None, total_counts=None,
                  figsize=None, label_fmt='CI/Age \u2264 {}'):
    """n x 2 age-rank figure(s) comparing any number of CI/Age cutoffs.

    Each entry in ``data_list`` becomes one row (first entry = top row).
    Columns are the low (left) and high (right) Pb/Pb spread thresholds.

    Parameters
    ----------
    data_list : list of dict
        One dict per row, ordered top to bottom. Each is keyed like
        ``create_comparison_figure``'s input ('lra_low', 'lra_high',
        'bre_low', ...) and filtered at that row's CI/Age cutoff.
    prec_labels : list
        One entry per row, same order as ``data_list`` (e.g. [0.5, 0.15] or
        ['0.5', '0.15']). Each is inserted into ``label_fmt``.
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
    figsize : tuple or None
        Defaults to (18, 4.5 * number of rows).
    label_fmt : str
        Format string for the row label; ``{}`` is replaced by the entry from
        ``prec_labels``. Use '{}' to supply the complete label text yourself.

    Returns
    -------
    Figure if ``name`` is given, otherwise a dict {section name: Figure}.
    """
    if len(data_list) != len(prec_labels):
        raise ValueError(
            f"data_list has {len(data_list)} entries but prec_labels has "
            f"{len(prec_labels)}; they must match.")
    if len(data_list) == 0:
        raise ValueError("data_list is empty")

    colors = GROUP_COLORS if colors is None else colors
    markers = GROUP_MARKERS if markers is None else markers

    def build(group):
        return _prec_comp_single(data_list, prec_labels, group, colors,
                                 markers, total_counts, thresholds, figsize,
                                 label_fmt)

    if name is not None:
        return build(name)
    return {group: build(group) for group in ['LRa', 'BRe', 'BRc']}


# =============================================================================
# Detrital zircon comparison
# =============================================================================

# Fallback styles if dz_styles is not given (one per zircon dataset, cycled)
_DZ_DEFAULT_STYLES = [
    {'color': '#dbb40c', 'marker': '^', 'alpha': 0.8},
    {'color': '#41b6c4', 'marker': 's', 'alpha': 0.8},
    {'color': '#bdbdbd', 'marker': 'v', 'alpha': 0.8},
]


def dz_comp(hem_data, dz_list, dz_styles=None, name='LRa',
            colors=None, markers=None, filter_type=None, thresholds=None,
            total_count=None, dz_errorbars=False, dz_size=6,
            hem_label=None, ax=None, figsize=(10, 5),
            xlim=(0, 4300), xtick_int=500, legend_loc='upper left',
            show_legend=True):
    """Overlay detrital zircon ages on a hematite age-rank plot.

    Each dataset (hematite and every zircon set) is ranked on its own with
    ``add_rank`` (oldest = 0, youngest = 50), so they share the same 0-50 rank
    axis and the plateaus can be compared directly regardless of n. The same
    geologic background stripes as the other age-rank plots are used.
    Zircon is drawn behind the hematite so the hematite stays readable.

    Parameters
    ----------
    hem_data : DataFrame
        Hematite ages with 'age' and 'ci' (and optionally 'rank'; if missing
        it is added). Pass one filter at a time, e.g. ``lra_10_lo``.
    dz_list : list of DataFrame
        One DataFrame per zircon sample, each with 'age' and 'ci'.
    dz_styles : list of dict or None
        One dict per entry of ``dz_list``. Keys: 'color', 'marker', 'alpha',
        'label' (plus any other ``ax.errorbar`` keyword, e.g. 'markersize').
        Missing keys fall back to defaults; if None, defaults are used and the
        label is taken from the 'sample' column when present.
    name : str
        Section key used to look up the hematite color / marker.
    colors, markers : dict or None
        Default to GROUP_COLORS / GROUP_MARKERS.
    filter_type : str or None
        'low' or 'high'. With ``thresholds`` it adds the Pb/Pb spread label.
    thresholds : dict or None
        {'low': value, 'high': value}
    total_count : int or None
        Total grains analyzed for the section; gives 'n= X/total' for hematite.
    dz_errorbars : bool
        Draw zircon age uncertainties (off by default; dense sets get busy).
    dz_size : float
        Zircon marker size (matplotlib ``markersize``).
    hem_label : str or None
        Legend label for hematite; defaults to '<name> hematite'.
    ax : matplotlib Axes or None
        Draw onto an existing axis; otherwise a new figure is made.
    legend_loc : str or tuple
        Passed to ``ax.legend``.
    show_legend : bool
        Set False to skip the legend (used by ``pdp_rank``).

    Returns
    -------
    (fig, ax)
    """
    if len(dz_list) == 0:
        raise ValueError("dz_list is empty")
    if dz_styles is not None and len(dz_styles) != len(dz_list):
        raise ValueError(
            f"dz_list has {len(dz_list)} entries but dz_styles has "
            f"{len(dz_styles)}; they must match.")

    colors = GROUP_COLORS if colors is None else colors
    markers = GROUP_MARKERS if markers is None else markers

    made_fig = ax is None
    if made_fig:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    add_geology_background(ax, include_labels=True)

    # --- Zircon (behind hematite) ---
    dz_entries = []
    for i, dz in enumerate(dz_list):
        dz = add_rank(dz.dropna(subset=['age']))
        style = dict(_DZ_DEFAULT_STYLES[i % len(_DZ_DEFAULT_STYLES)])
        if dz_styles is not None:
            style.update(dz_styles[i])      # copy; caller's dict untouched

        color = style.pop('color')
        label = style.pop('label', None)
        if label is None:
            label = (str(dz['sample'].iloc[0]) if 'sample' in dz.columns
                     and not dz.empty else f'Zircon {i + 1}')
        style.setdefault('markersize', dz_size)
        style.setdefault('markeredgecolor', 'black')
        style.setdefault('markeredgewidth', 0.5)

        dz_entries.append(f'{label} (n= {len(dz)})')
        ax.errorbar(dz['age'], dz['rank'],
                    xerr=dz['ci'] if dz_errorbars else None,
                    mfc=color, ecolor=color, ls='', zorder=2,
                    label=dz_entries[-1], **style)

    # --- Hematite (on top) ---
    hem = hem_data if 'rank' in hem_data.columns else add_rank(hem_data)
    n_hem = len(hem)
    n_text = f'n= {n_hem}' if total_count is None else f'n= {n_hem}/{total_count}'
    hem_label = f'{name} hematite' if hem_label is None else hem_label
    spread = ''
    if filter_type is not None and thresholds is not None:
        spread = (f'\n$^{{207}}$Pb/$^{{206}}$Pb spread >{thresholds[filter_type]}')
    hem_entry = f'{hem_label} ({n_text}){spread}'
    if not hem.empty:
        ax.errorbar(hem['age'], hem['rank'], xerr=hem['ci'],
                    marker=markers[name], mfc=colors[name], ecolor=colors[name],
                    markeredgecolor='black', ls='', zorder=4,
                    label=hem_entry)
    else:
        ax.plot([], [], marker=markers[name], mfc=colors[name],
                markeredgecolor='black', ls='',
                label=hem_entry)

    ax.set_ylim(-2.5, 52.5)

    _format_age_axis(ax, xlim=xlim, xtick_int=xtick_int)
    ax.set_xlabel('Age (Ma)', fontsize=16)
    ax.set_title(name, fontsize=20)

    if show_legend:
        handles, labels = ax.get_legend_handles_labels()
        data_labels = [hem_entry] + dz_entries
        order = ([labels.index(l) for l in data_labels]
                 + [j for j, l in enumerate(labels) if l not in data_labels])
        leg = ax.legend([handles[j] for j in order], [labels[j] for j in order],
                        fancybox=False, framealpha=1, edgecolor='k', fontsize=12,
                        loc=legend_loc)
        leg.set_rasterized(True)

    if made_fig:
        fig.tight_layout()
    return fig, ax


def _pdp_curve(ages, sigmas, x):
    """Probability density plot: sum of one Gaussian per age, unit area.

    Each Gaussian is centered on an age with a standard deviation equal to
    that age's 1-sigma uncertainty. Returns zeros if there are no ages.
    """
    ages = np.asarray(ages, dtype=float)
    sigmas = np.asarray(sigmas, dtype=float)
    if ages.size == 0:
        return np.zeros_like(x, dtype=float)

    z = (x[:, None] - ages[None, :]) / sigmas[None, :]
    dens = np.exp(-0.5 * z ** 2) / (sigmas[None, :] * np.sqrt(2 * np.pi))
    curve = dens.sum(axis=1)

    # Normalize over the plotted range so every dataset has unit area, which
    # keeps a 30-age and a 140-age dataset comparable.
    area = float(np.sum((curve[1:] + curve[:-1]) * np.diff(x)) / 2)
    return curve / area if area > 0 else curve


def pdp(hem_data, dz_list, dz_styles=None, hem_style=None, name='LRa',
        colors=None, ci_sigma=2, min_sigma=1.0, filter_type=None,
        thresholds=None, total_count=None, ax=None, figsize=(10, 6),
        xlim=(0, 4300), xtick_int=500, legend_loc='upper left',
        fill_alpha=None, step=1.0, show_legend=True):
    """Probability density plots (sum of Gaussians) for hematite and zircon.

    Every dataset is treated identically: each age becomes a Gaussian with a
    width set by its own uncertainty, the Gaussians are summed, and the
    curve is normalized to unit area. Drawn on the same geologic stripes as
    the age-rank plots, with a translucent fill and a solid outline.

    Parameters
    ----------
    hem_data : DataFrame
        Hematite ages with 'age' and 'ci'.
    dz_list : list of DataFrame
        One DataFrame per zircon sample, each with 'age' and 'ci'.
    dz_styles : list of dict or None
        One dict per entry of ``dz_list``; uses 'color', 'alpha' and 'label'
        (markers and other keys are ignored here). Missing keys fall back
        to defaults, and the label to the 'sample' column.
    hem_style : dict or None
        Same keys for the hematite curve. Defaults to the section color from
        GROUP_COLORS, alpha 0.5 and label '<name> hematite'.
    name : str
        Section key, used for the default hematite color and the title.
    colors : dict or None
        Defaults to GROUP_COLORS.
    ci_sigma : {1, 2}
        What the 'ci' columns are. Gaussian widths need 1-sigma, so the
        default (2, i.e. ci is 2-sigma) halves them. Use 1 if ci is already
        1-sigma.
    min_sigma : float
        Floor (Ma) on the Gaussian width, so an extremely precise age cannot
        become a numerical spike.
    filter_type, thresholds, total_count
        As in ``dz_comp``: they add the Pb/Pb spread and 'n= X/total' to the
        hematite legend entry.
    ax : matplotlib Axes or None
        Draw onto an existing axis; otherwise a new figure is made.
    fill_alpha : float or None
        Overrides every dataset's alpha for the fill.
    step : float
        Grid spacing in Ma.
    show_legend : bool
        Set False to skip the legend (used by ``pdp_rank``).

    Returns
    -------
    (fig, ax)
    """
    if len(dz_list) == 0:
        raise ValueError("dz_list is empty")
    if dz_styles is not None and len(dz_styles) != len(dz_list):
        raise ValueError(
            f"dz_list has {len(dz_list)} entries but dz_styles has "
            f"{len(dz_styles)}; they must match.")
    if ci_sigma not in (1, 2):
        raise ValueError("ci_sigma must be 1 or 2")

    colors = GROUP_COLORS if colors is None else colors

    made_fig = ax is None
    if made_fig:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    add_geology_background(ax, include_labels=True)

    x = np.arange(xlim[0], xlim[1] + step, step)

    def draw(df, style, n_text, extra, zorder):
        df = df.dropna(subset=['age', 'ci'])
        sig = np.maximum(df['ci'].to_numpy(dtype=float) / ci_sigma, min_sigma)
        curve = _pdp_curve(df['age'], sig, x)

        color = style['color']
        alpha = style['alpha'] if fill_alpha is None else fill_alpha
        entry = f"{style['label']} ({n_text(len(df))}){extra}"
        ax.fill_between(x, 0, curve, color=color, alpha=alpha, lw=0,
                        zorder=zorder, label=entry)
        ax.plot(x, curve, color=color, lw=1.5, zorder=zorder + 0.1)
        return entry

    # --- Zircon (behind hematite) ---
    dz_entries = []
    for i, dz in enumerate(dz_list):
        style = dict(_DZ_DEFAULT_STYLES[i % len(_DZ_DEFAULT_STYLES)])
        if dz_styles is not None:
            style.update(dz_styles[i])
        if style.get('label') is None:
            style['label'] = (str(dz['sample'].iloc[0])
                              if 'sample' in dz.columns and not dz.empty
                              else f'Zircon {i + 1}')
        dz_entries.append(draw(dz, style, lambda n: f'n= {n}', '', 2))

    # --- Hematite (on top) ---
    style = {'color': colors[name], 'alpha': 0.5, 'label': f'{name} hematite'}
    if hem_style is not None:
        style.update(hem_style)
    extra = ''
    if filter_type is not None and thresholds is not None:
        extra = (f'\n$^{{207}}$Pb/$^{{206}}$Pb spread '
                 f'>{thresholds[filter_type]}')
    n_text = ((lambda n: f'n= {n}') if total_count is None
              else (lambda n: f'n= {n}/{total_count}'))
    hem_entry = draw(hem_data, style, n_text, extra, 4)

    _format_age_axis(ax, xlim=xlim, xtick_int=xtick_int)
    # Density is the point of this plot, so bring the y-axis back
    ax.get_yaxis().set_visible(True)
    ax.spines['left'].set_visible(True)
    ax.set_ylim(bottom=0)
    ax.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    ax.set_ylabel('Probability density', fontsize=16)
    ax.set_xlabel('Age (Ma)', fontsize=16)
    ax.set_title(name, fontsize=20)

    if show_legend:
        handles, labels = ax.get_legend_handles_labels()
        data_labels = [hem_entry] + dz_entries
        order = ([labels.index(l) for l in data_labels]
                 + [j for j, l in enumerate(labels) if l not in data_labels])
        leg = ax.legend([handles[j] for j in order], [labels[j] for j in order],
                        fancybox=False, framealpha=1, edgecolor='k', fontsize=12,
                        loc=legend_loc)
        leg.set_rasterized(True)

    if made_fig:
        fig.tight_layout()
    return fig, ax


def _circle_label(ax, text, loc, fontsize=20):
    """Bold letter in a white circle, positioned in axes coordinates."""
    ax.text(loc[0], loc[1], text, transform=ax.transAxes, fontsize=fontsize,
            fontweight='bold', va='center', ha='left', clip_on=False,
            bbox=dict(boxstyle='circle,pad=0.2', fc='white', ec='black',
                      alpha=1.0), zorder=10)


def pdp_rank(hem_data, dz_list, dz_styles=None, hem_style=None, name='LRa',
             colors=None, markers=None, filter_type=None, thresholds=None,
             total_count=None, dz_errorbars=False, dz_size=6, hem_label=None,
             ci_sigma=2, min_sigma=1.0, fill_alpha=None, step=1.0,
             xlim=(0, 4300), xtick_int=500, legend_loc='upper left',
             legend_panel='rank', figsize=(10, 10), height_ratios=(1, 1),
             panel_labels=('A', 'B'), a_loc=(0.02, 1.1), b_loc=(0.02, 0.08)):
    """Age-rank (A, top) and probability density (B, bottom) in one figure.

    Calls ``dz_comp`` for the top panel and ``pdp`` for the bottom panel on
    the same geologic stripes and age range. Arguments are those of the two
    functions; see their docstrings for details.

    Parameters
    ----------
    hem_data, dz_list, dz_styles, name, colors, filter_type, thresholds,
    total_count, xlim, xtick_int, legend_loc
        Shared by both panels.
    hem_style : dict or None
        Hematite style ('color', 'alpha', 'label') for the PDP. A 'color'
        here also recolors the hematite markers on the rank panel, and a
        'label' is used for the rank legend too.
    markers, dz_errorbars, dz_size, hem_label
        Age-rank panel only (``dz_comp``).
    ci_sigma, min_sigma, fill_alpha, step
        PDP panel only (``pdp``).
    legend_panel : {'rank', 'pdp', 'both', 'none'}
        Which panel carries the legend. Default 'rank' (one legend only).
    figsize : tuple
    height_ratios : tuple
        Relative heights of the rank and PDP panels.
    panel_labels : (str, str)
        Letters for the top and bottom panels; None for no labels.
    a_loc, b_loc : (float, float)
        Label positions in axes coordinates of each panel. Default puts A
        above the top-left of the rank panel and B in the lower-left corner
        of the PDP panel.

    Returns
    -------
    (fig, (ax_rank, ax_pdp))
    """
    if legend_panel not in ('rank', 'pdp', 'both', 'none'):
        raise ValueError("legend_panel must be 'rank', 'pdp', 'both' or 'none'")

    colors = dict(GROUP_COLORS if colors is None else colors)
    hem_style = dict(hem_style) if hem_style else {}
    # Keep hematite color / label consistent between the two panels
    if 'color' in hem_style:
        colors[name] = hem_style['color']
    if hem_label is None:
        hem_label = hem_style.get('label')
    elif 'label' not in hem_style:
        hem_style['label'] = hem_label

    fig, (ax_rank, ax_pdp) = plt.subplots(
        nrows=2, ncols=1, figsize=figsize,
        gridspec_kw={'height_ratios': list(height_ratios)})

    dz_comp(hem_data, dz_list, dz_styles, name=name, colors=colors,
            markers=markers, filter_type=filter_type, thresholds=thresholds,
            total_count=total_count, dz_errorbars=dz_errorbars,
            dz_size=dz_size, hem_label=hem_label, ax=ax_rank, xlim=xlim,
            xtick_int=xtick_int, legend_loc=legend_loc,
            show_legend=legend_panel in ('rank', 'both'))

    pdp(hem_data, dz_list, dz_styles, hem_style=hem_style or None, name=name,
        colors=colors, ci_sigma=ci_sigma, min_sigma=min_sigma,
        filter_type=filter_type, thresholds=thresholds,
        total_count=total_count, ax=ax_pdp, xlim=xlim, xtick_int=xtick_int,
        legend_loc=legend_loc, fill_alpha=fill_alpha, step=step,
        show_legend=legend_panel in ('pdp', 'both'))

    # One title / x-label for the pair
    ax_pdp.set_title('')
    ax_rank.set_xlabel('')

    if panel_labels is not None:
        _circle_label(ax_rank, panel_labels[0], a_loc)
        _circle_label(ax_pdp, panel_labels[1], b_loc)

    fig.tight_layout()
    return fig, (ax_rank, ax_pdp)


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