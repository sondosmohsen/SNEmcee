import corner
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import os

CORNER_KWARGS = dict(
    smooth=0.9,
    label_kwargs=dict(fontsize=19),
    title_kwargs=dict(fontsize=19),
    quantiles=[0.16, 0.84],
    levels=(1 - np.exp(-0.5), 1 - np.exp(-2), 1 - np.exp(-9 / 2.)),
    plot_density=False,
    plot_datapoints=False,
    fill_contours=True,
    # show_titles=True,
    # max_n_ticks=3,
)

def overlaid_corner(samples_list, sample_labels, corner_range, param_labels, output_dir, filename, truths=None):
    """Plot multiple posterior distributions on the same corner plot."""
    n = len(samples_list)
    _, ndim = samples_list[0].shape
    max_len = max(len(s) for s in samples_list)
    cmap = plt.get_cmap('jet', n)
    colors = [cmap(i) for i in range(n)]

    fig = None
    fixed_csm_sets = []

    for idx, samples in enumerate(samples_list):
        columns = list(getattr(samples, 'columns', []))
        fixed = set()

        if 'R' in columns and 'K' in columns:
            if np.all(samples['R'] == 0) and np.all(samples['K'] == 0):
                fixed = {columns.index('R'), columns.index('K')}

        # Remember existing artists so other models are not removed.
        previous = {}
        if fig is not None and fixed:
            axes = np.asarray(fig.axes).reshape(ndim, ndim)
            for i in range(ndim):
                for j in range(i + 1):
                    if i in fixed or j in fixed:
                        ax = axes[i, j]
                        previous[i, j] = (
                            set(ax.lines) | set(ax.patches) | set(ax.collections),
                            ax.get_ylim()
                        )

        fig = corner.corner(
            samples,
            fig=fig,
            range=corner_range,
            weights=get_normalisation_weight(len(samples), max_len),
            labels=param_labels,
            color=colors[idx],
            **CORNER_KWARGS
        )

        # Remove artificial distributions involving fixed CSM parameters.
        if fixed:
            axes = np.asarray(fig.axes).reshape(ndim, ndim)
            for i in range(ndim):
                for j in range(i + 1):
                    if i not in fixed and j not in fixed:
                        continue

                    ax = axes[i, j]
                    old_artists, old_ylim = previous.get(
                        (i, j), (set(), (0, 1))
                    )

                    artists = list(ax.lines) + list(ax.patches) + list(ax.collections)

                    for artist in artists:
                        if artist not in old_artists:
                            artist.remove()

                    if i == j:
                        ax.set_ylim(old_ylim)

            fixed_csm_sets.append((fixed, colors[idx]))

    # Show fixed CSM values only on the diagonal.
    axes = np.asarray(fig.axes).reshape(ndim, ndim)

    for fixed, color in fixed_csm_sets:
        for i in fixed:
            axes[i, i].axvline(
                0, color=color, linewidth=1.5, clip_on=False, zorder=10
            )

    # Preserve optional reference values used in interpolation tests.
    if truths is not None:
        corner.overplot_lines(fig, truths, color='black', linestyle='--')
        corner.overplot_points(
            fig, [[np.nan if t is None else t for t in truths]],
            marker='s', color='black'
        )

    plt.legend(
        handles=[
            mlines.Line2D([], [], color=colors[i], label=sample_labels[i])
            for i in range(n)
        ],
        fontsize=34, frameon=False,
        bbox_to_anchor=(1, ndim), loc="upper right"
    )

    plt.savefig(os.path.join(output_dir, filename + '_corner.pdf'))
    plt.close()


def get_normalisation_weight(len_current_samples, len_of_longest_samples):
    return np.ones(len_current_samples) * (len_of_longest_samples / len_current_samples)

