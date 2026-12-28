"""Plot admixture

Author: Shujia Huang
Date: 2021-05-01
"""
import warnings
import numpy as np
import pandas as pd

from ..algorithm import hierarchical_cluster
from .._core import styled_plot, resolve_colors, color_cycle, get_or_create_axes


def _draw_admixtureplot(
        data=None,
        group_order=None,
        linewidth=1.0,
        edgewidth=1.0,
        palette="tab10",
        xticklabels=None,
        xticklabel_kws=None,
        ylabel=None,
        ylabel_kws=None,
        hierarchical_kws=None,
        set_xticklabel_top=False,
        ax=None
):
    """Plot admixture.

    Parameters
    ----------
    data : dict.
        Input data structure. The key of `data` is the name of sub population and the
        value of `data` is a pandas.DataFrame which contain the admixture output (.Q)
        of the specify population. e.g:
        data = {"sub-pop1": pandas.DataFrame("admixture result(.Q) for 'sub-pop1'"),
                "sub-pop2": pandas.DataFrame("admixture result(.Q) for 'sub-pop2'")}

    group_order : vector of strings, optional
        Specify the order of processing and plotting for the estimating sub populations.
    """
    # When called via the ``@styled_plot``-decorated ``admixtureplot`` the axes
    # already exists; when called directly, create the historical default.
    ax = get_or_create_axes(ax, figsize=(14, 2), apply_spines=False,
                            facecolor="w", constrained_layout=True)
    # Reordered frames are stored back into this mapping below; use a shallow
    # copy so plotting does not mutate the caller's dictionary.
    data = dict(data)
    if hierarchical_kws is None:
        hierarchical_kws = {"method": "average", "metric": "euclidean"}
    if "axis" not in hierarchical_kws:
        hierarchical_kws["axis"] = 0  # row axis (by sample) to use to calculate cluster.

    if group_order is None:
        # Dict insertion order gives deterministic, user-controlled groups;
        # set() made the plotted order vary between Python processes.
        group_order = list(data.keys())

    n = 0
    for g in group_order:
        n += len(data[g])
        if len(data[g]) > 1:
            # Only for the group sample larger than 1 need cluster.
            hc = hierarchical_cluster(data=data[g], **hierarchical_kws)
            data[g] = hc.data.iloc[hc.reordered_index]  # re-order data.

    x = np.arange(n)
    base_y = np.zeros(len(x))

    k_names = data[group_order[0]].columns
    colors = resolve_colors(palette, n_colors=len(k_names))
    palette = color_cycle(colors)
    if len(colors) < len(k_names):
        msg = ("The categories of colors setting by `palette` is less than "
               "the number of estimating sub populations (K) in admixture, "
               "which could cause a confuse plot. Please reset the palette.")
        warnings.warn(msg)

    bar_width = 1.0
    for k in k_names:
        c = next(palette)  # one color for one 'k'
        start_g_pos = 0
        add_y = []
        for g in group_order:  # keep group order
            try:
                y = data[g][k]
                end_g_pos = start_g_pos + len(y)
                ax.bar(x[start_g_pos:end_g_pos] + 0.5 * bar_width, y,
                       bottom=base_y[start_g_pos:end_g_pos],
                       color=c, width=bar_width, linewidth=0)

                start_g_pos = end_g_pos
                add_y.append(y)
            except KeyError:
                raise KeyError("KeyError: '%s'. Missing in 'group_order'." % g)

        base_y += np.array(pd.concat(add_y, axis=0))

    g_pos = 0
    xticks_pos = []
    for g in group_order:  # make group order
        g_size = len(data[g])
        xticks_pos.append(g_pos + 0.5 * g_size)

        g_pos += g_size
        ax.axvline(x=g_pos, color="k", lw=linewidth)

    ax.spines["left"].set_linewidth(edgewidth)
    ax.spines["top"].set_linewidth(edgewidth)
    ax.spines["right"].set_linewidth(edgewidth)
    ax.spines["bottom"].set_linewidth(edgewidth)

    if set_xticklabel_top:
        ax.xaxis.tick_top()

    ax.set_xlim([x[0], x[-1]+bar_width])
    ax.set_ylim([0, 1.0])
    ax.tick_params(bottom=False, top=False, left=False, right=False)

    if xticklabel_kws is None:
        xticklabel_kws = {}

    if xticklabels and (len(group_order) != len(xticklabels)):
        raise ValueError("The size of 'xticklabels'(%d) is not the same with "
                         "'group_order'(%d)." % (len(xticklabels), len(group_order)))

    ax.set_xticks(xticks_pos)
    ax.set_xticklabels(group_order if xticklabels is None else xticklabels,
                       **xticklabel_kws)

    if ylabel_kws is None:
        ylabel_kws = {}

    ax.set_ylabel(ylabel, **ylabel_kws)
    ax.set_yticks([])

    return ax


def _load_admixture_from_file(in_admixture_fname, in_sample_info_fname, shuffle_popsample_kws=None):
    if ("axis" in shuffle_popsample_kws) and (shuffle_popsample_kws["axis"] == 1):
        warnings.warn("axis=1 means sampling the data by columns, Which is not "
                      "allow and may not be right in admixture data.")

    df = pd.read_table(in_admixture_fname, sep=" ", header=None)
    sample_info = pd.read_table(in_sample_info_fname, header=None, names=["Group"])
    # Preserve first appearance in the sample-info file for stable defaults.
    popset = list(dict.fromkeys(sample_info["Group"]))

    if len(sample_info) != len(df):
        raise ValueError("The size of sample_info(%d) and input admixture result(%d) "
                         "must be the same." % (len(sample_info), len(df)))

    data = {}
    for g in popset:
        g_data = df[sample_info["Group"] == g].copy()  # Get specify group data according to the order of sample_info
        g_size = len(g_data)
        if shuffle_popsample_kws:
            shuffle_raw_n = shuffle_popsample_kws["n"] if "n" in shuffle_popsample_kws else None
            if shuffle_raw_n and shuffle_raw_n > g_size:
                shuffle_popsample_kws["n"] = g_size
                data[g] = g_data.sample(**shuffle_popsample_kws)
                shuffle_popsample_kws["n"] = shuffle_raw_n  # reset to the raw shuffle N
            else:
                data[g] = g_data.sample(**shuffle_popsample_kws)
        else:
            data[g] = g_data

    return data


@styled_plot(figsize=(14, 2), apply_spines=False,
             subplot_kws={"facecolor": "w", "constrained_layout": True})
def admixtureplot(
        data,
        population_info=None,
        shuffle_popsample_kws=None,
        group_order=None,
        linewidth=1.0,
        edgewidth=1.0,
        palette="tab10",
        xticklabels=None,
        xticklabel_kws=None,
        ylabel=None,
        ylabel_kws=None,
        hierarchical_kws=None,
        set_xticklabel_top=False,
        style=None,
        ax=None
):
    """Plot admixture.

        Parameters
        ----------
        data : a file path to the admixture output(.Q) or a dict.
            Input data structure.
            The key of `data` is the name of sub population and the value of `data`
            is a pandas.DataFrame which contain the admixture output (.Q) of the
            specify population if `data` is a dict. e.g:
            data = {"sub-pop1": pandas.DataFrame("admixture result(.Q) for 'sub-pop1'"),
                    "sub-pop2": pandas.DataFrame("admixture result(.Q) for 'sub-pop2'")}

        population_info : String or None, optional
            File path to a sample information list, each line only contain a group information
            for admixture row.

        shuffle_popsample_kws : key, value pairings, or None, optional
            The keyword argument of `pandas.sample` method to sample rows (in random order) for
            each group of population. If None, keep the raw data.

        group_order : vector of strings, optional
            Specify the order of processing and plotting for the estimating sub populations.

        linewidth : float, optional, default: 1.0
            Set the line width in plot

        edgewidth : float, optional, default: 1.0
            Set the frame edge width in plot

        palette : string, list, or :class:`matplotlib.colors.Colormap`, optional, default: tab10.
            String values are passed to :func:`generate_colors`. List values imply categorical
            mapping, while a colormap object implies numeric mapping.

        xticklabels : list, optional
            The label texts of x-axis.

        xticklabel_kws : key, value pairings, or None, optional
            Other keyword arguments are passed to set xtick labels in
            maplotlib.axis.Axes.set_xticklabels.

        ylabel : string, optional
            Set the y axis label of the current axis. The label will set to be the
            column number of admixture output if ylabel is None.

        ylabel_kws : key, value pairings, or None, optional
            Other keyword arguments are passed to set y label in
            ``maplotlib.axis.Axes.set_ylabel``.

        hierarchical_kws : key, value pairings, or None, optional
            Other keyword arguments are passed to set the hierarchical clustering in
            ``geneview.algorithm.hierarchical_cluster``.

        set_xticklabel_top : bool, optional
            Place the x-axis ticklabels at the top of the image. Default: False

        style : str, PlotStyle, or None, optional
            Plot style to apply. Can be a registered style name (e.g. "nature",
            "science", "cell"), a PlotStyle object, or None (the default) to use
            the currently active style.

        ax : matplotlib axis, optional
            Axis to plot on, otherwise define a subplot by ``admixtureplot()``.

        Returns
        -------
        ax : matplotlib Axes
            Axes object with the admixtureplot.

        Examples
        --------

        A simple admixture plot example.

        .. plot::
            :context: close-figs

            >>> from geneview.utils import load_dataset
            >>> from geneview import admixtureplot
            >>> admixture_fn = load_dataset("admixture_output.Q")
            >>> population_fn = load_dataset("admixture_population.info")
            >>> ax = admixtureplot(data=admixture_fn, population_info=population_fn, set_xticklabel_top=True)
            >>> ax = admixtureplot(data=admixture_fn, population_info=population_fn)

        Plot the admixture by a specify population order

        .. plot::
            :context: close-figs

            >>> pop_group_1kg = ["KHV", "CDX", "CHS", "CHB", "JPT", "BEB", "STU", "ITU",
            ...                  "GIH", "PJL", "FIN", "CEU", "GBR", "IBS", "TSI", "PEL",
            ...                  "PUR", "MXL", "CLM", "ASW", "ACB", "GWD", "MSL", "YRI",
            ...                  "ESN", "LWK"]
            >>> ax = admixtureplot(data=admixture_fn, population_info=population_fn,
            ...                    group_order=pop_group_1kg)

        Setting the ``shuffle_popsample_kws`` argument if you wish to sample some samples for each
        population group in the admixture plot.

        only sampling 80 samples for each population group.
        .. plot::
            :context: close-figs

            >>> ax = admixtureplot(data=admixture_fn, edgewidth=1.0,
            ...                    population_info=population_fn,
            ...                    shuffle_popsample_kws={"n": 80},
            ...                    group_order=pop_group_1kg)

        Or specifies the fraction of each group population.

        .. plot::
            :context: close-figs

            >>> ax = admixtureplot(data=admixture_fn,
            ...                    population_info=population_fn,
            ...                    shuffle_popsample_kws={"frac": 0.2},
            ...                    group_order=pop_group_1kg)

        0.2 in `shuffle_popsample_kws` means shuffle 20% of the data for each estimate poplation group
        in random order.

        ``admixtureplot()`` also allow you to define your own data (in dict type) by manual.

        .. plot::
            :context: close-figs

            >>> df = pd.read_table(admixture_fn, sep=" ", header=None)
            >>> sample_info = pd.read_table(population_fn, sep="\\t", header=None, names=["Group"])
            >>> pop_set = set(sample_info["Group"])
            >>> data = {}
            >>> for g in pop_set:
            ...     g_data = df[sample_info["Group"]==g].copy()
            ...     # Sub sampling: keep less than 140 samples for each group
            ...     data[g] = g_data.sample(n=140, random_state=100) if len(g_data)>140 else g_data

            # Plot the figure
            >>> import matplotlib.pyplot as plt
            >>> f, ax = plt.subplots(1, 1, figsize=(14, 3), facecolor="w", constrained_layout=True, dpi=300)
            >>> ax = admixtureplot(data=data,
            ...                    group_order=pop_group_1kg,
            ...                    edgewidth=2.0,
            ...                    palette="Set1",
            ...                    xticklabel_kws={"rotation": "vertical"},
            ...                    ylabel="K=11",
            ...                    ylabel_kws={"rotation": 0, "ha": "right"},
            ...                    ax=ax)

    """
    if shuffle_popsample_kws is None:
        shuffle_popsample_kws = {}

    if (population_info is not None) and (not isinstance(population_info, str)):
        raise ValueError("`population_info` must be a file path which contain "
                         "the population information for each row of admixture "
                         "result. One element per line.")

    if (population_info is None) and (not isinstance(data, dict)):
        raise ValueError("``data`` must be a dictionary and the key should be the group "
                         "information, values should be a dataframe which contain the result "
                         "of admixture if the ``population_info`` argument is None.")

    if (not isinstance(data, dict)) and (not isinstance(data, str)):
        raise ValueError("`data` should be a dict or a file path to the admixture output(.Q).")

    if isinstance(data, str):
        data = _load_admixture_from_file(
            data, population_info, shuffle_popsample_kws=shuffle_popsample_kws
        )

    # infer ylabel if ylabel is None
    if ylabel is None:
        g = list(data.keys())[0]
        ylabel = "K=%d" % len(data[g].columns)

    # ``ax`` and the active style are handled by the ``@styled_plot`` decorator.
    return _draw_admixtureplot(data=data,
                               group_order=group_order,
                               linewidth=linewidth,
                               edgewidth=edgewidth,
                               palette=palette,
                               xticklabels=xticklabels,
                               xticklabel_kws=xticklabel_kws,
                               ylabel=ylabel,
                               ylabel_kws=ylabel_kws,
                               hierarchical_kws=hierarchical_kws,
                               set_xticklabel_top=set_xticklabel_top,
                               ax=ax)
