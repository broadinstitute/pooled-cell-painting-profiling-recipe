import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn.objects as so
from matplotlib.patches import Circle, RegularPolygon
from matplotlib.path import Path
from matplotlib.projections import register_projection
from matplotlib.projections.polar import PolarAxes
from matplotlib.spines import Spine
from matplotlib.transforms import Affine2D


def make_loc_df(sites_per_image_grid_side):
    # Creates x, y coordinates for plotting per-plate views.
    # Assumes image numbering starts in upper left corner and proceeds down
    final_order = []
    for i in range(1, sites_per_image_grid_side + 1):
        build_seq = list(
            zip(
                ([i] * (sites_per_image_grid_side + 1)),
                reversed(range(1, (sites_per_image_grid_side + 1))),
            )
        )
        final_order += build_seq
    sites_list = [
        *range(1, (sites_per_image_grid_side * sites_per_image_grid_side) + 1)
    ]
    loc_df = (
        pd.DataFrame(final_order)
        .rename(columns={0: "x_loc", 1: "y_loc"})
        .assign(Metadata_Site=sites_list)
        .astype({"Metadata_Site": int})
    )
    return loc_df

def apply_margin_titles(fig, col_order, row_order):
    # Replaces the "{col} | {row}" title seaborn.objects puts on every facet
    # with a single column label on the top row and a single row label on
    # the rightmost column, so each label appears once instead of once per subplot.
    numcols = len(col_order)
    numrows = len(row_order)
    for r in range(numrows):
        for c in range(numcols):
            ax = fig.axes[r * numcols + c]
            ax.set_title(str(col_order[c]) if r == 0 else "")
            if c == numcols - 1:
                ax.text(
                    1.05,
                    0.5,
                    str(row_order[r]),
                    transform=ax.transAxes,
                    rotation=270,
                    va="center",
                    ha="left",
                )

def make_plate_layout_plots(images_df, colorby, title, outpath, legend=False):
    """Plot a per-site value across every well, laid out like the physical plate.

    Each well is a panel of site squares, titled with the well name. Within a
    plate, the letter of the well name is the row and the number is the column
    (A01 is top-left); names that don't fit that pattern are laid out in a
    near-square grid in natural sort order instead. Each plate
    is drawn as its own block, side by side, in one shared figure with one
    shared color scale.
    """
    import re

    import seaborn as sns
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    df = images_df.copy()
    df["Metadata_Well"] = df["Metadata_Well"].astype(str)
    wells = df["Metadata_Well"].unique()

    # Place each well in a (row, col) panel of the layout. Names like A01 map to
    # row A, column 1. If any name doesn't look like letter(s)+number, fall back
    # to a near-square grid of wells in natural sort order (A2 before A10).
    parsed = pd.Series(wells, index=wells).str.extract(r"^([A-Za-z]+)(\d+)$")
    if parsed.notna().all().all():
        letters = sorted(parsed[0].str.upper().unique(), key=lambda r: (len(r), r))
        numbers = sorted(parsed[1].astype(int).unique())
        well_pos = {
            w: (letters.index(parsed.loc[w, 0].upper()), numbers.index(int(parsed.loc[w, 1])))
            for w in wells
        }
        nrows, ncols = len(letters), len(numbers)
    else:
        def natural_key(name):
            return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)]

        ordered = sorted(wells, key=natural_key)
        ncols = int(np.ceil(np.sqrt(len(ordered))))
        nrows = int(np.ceil(len(ordered) / ncols))
        well_pos = {w: divmod(i, ncols) for i, w in enumerate(ordered)}
    well_at = {pos: w for w, pos in well_pos.items()}

    grid_side = int(df[["x_loc", "y_loc"]].max().max())
    plates = sorted(df["Metadata_Plate"].unique())

    cmap = sns.color_palette("ch:", as_cmap=True)
    norm = Normalize(vmin=df[colorby].min(), vmax=df[colorby].max())
    # Per-panel size in inches: smaller when there are many wells
    panel = 3.0 if nrows * ncols == 1 else 1.8
    label_w = 0.6
    plate_w = ncols * panel + label_w
    plate_h = nrows * panel + 0.9
    cbar_w = 1.2 if legend else 0.0

    fig = plt.figure(
        figsize=(plate_w * len(plates) + cbar_w, plate_h), layout="constrained"
    )
    width_ratios = [plate_w] * len(plates) + ([cbar_w] if legend else [])
    subfigs = fig.subfigures(1, len(width_ratios), width_ratios=width_ratios)
    subfigs = np.atleast_1d(subfigs)

    for sf, plate in zip(subfigs, plates):
        axes = sf.subplots(nrows, ncols, squeeze=False)
        plate_df = df[df["Metadata_Plate"] == plate]
        for r in range(nrows):
            for c in range(ncols):
                ax = axes[r][c]
                ax.set_box_aspect(1)
                ax.set_xticks([])
                ax.set_yticks([])
                ax.set_xlim(0.5, grid_side + 0.5)
                ax.set_ylim(0.5, grid_side + 0.5)
                well = well_at.get((r, c))
                if well is None:
                    continue  # no well at this position: leave the panel blank
                ax.set_title(well)
                well_df = plate_df[plate_df["Metadata_Well"] == well]
                if well_df.empty:
                    continue  # well not in this plate: leave the panel blank
                grid = np.full((grid_side, grid_side), np.nan)
                for _, site in well_df.iterrows():
                    grid[int(site["y_loc"]) - 1, int(site["x_loc"]) - 1] = site[colorby]
                ax.imshow(
                    grid,
                    origin="lower",
                    extent=(0.5, grid_side + 0.5, 0.5, grid_side + 0.5),
                    cmap=cmap,
                    norm=norm,
                    interpolation="nearest",
                    aspect="auto",
                )
                for _, site in well_df.iterrows():
                    rgba = cmap(norm(site[colorby])) if pd.notna(site[colorby]) else (1, 1, 1, 1)
                    luminance = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                    ax.text(
                        site["x_loc"],
                        site["y_loc"],
                        str(int(site["Metadata_Site"])),
                        ha="center",
                        va="center",
                        fontsize=max(6, 14 - grid_side),
                        color="white" if luminance < 0.6 else "black",
                    )
        sf.suptitle(str(plate))

    if legend:
        cbar_sf = subfigs[-1]
        cbar_ax = cbar_sf.add_axes([0.1, 0.25, 0.25, 0.5])
        fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cbar_ax)
    # Sit the overall title above the top of the figure so it can't collide
    # with the per-plate titles
    fig.suptitle(title, y=1.0, va="bottom", fontsize="large")
    fig.savefig(outpath, dpi=300, bbox_inches="tight", pad_inches=0.3)
    plt.close(fig)

def radar_factory(num_vars, name, frame='circle'):
    """
    Create a radar chart with `num_vars` Axes.

    This function creates a RadarAxes projection and registers it.

    Parameters
    ----------
    num_vars : int
        Number of variables for radar chart.
    frame : {'circle', 'polygon'}
        Shape of frame surrounding Axes.

    """
    # calculate evenly-spaced axis angles
    theta = np.linspace(0, 2*np.pi, num_vars, endpoint=False)
    radar_name = f'radar_{name}'

    class RadarTransform(PolarAxes.PolarTransform):

        def transform_path_non_affine(self, path):
            # Paths with non-unit interpolation steps correspond to gridlines,
            # in which case we force interpolation (to defeat PolarTransform's
            # autoconversion to circular arcs).
            if path._interpolation_steps > 1:
                path = path.interpolated(num_vars)
            return Path(self.transform(path.vertices), path.codes)

    class RadarAxes(PolarAxes):

        name = radar_name
        PolarTransform = RadarTransform

        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            # rotate plot such that the first axis is at the top
            self.set_theta_zero_location('N')

        def fill(self, *args, closed=True, **kwargs):
            """Override fill so that line is closed by default"""
            return super().fill(closed=closed, *args, **kwargs)

        def plot(self, *args, **kwargs):
            """Override plot so that line is closed by default"""
            lines = super().plot(*args, **kwargs)
            for line in lines:
                self._close_line(line)

        def _close_line(self, line):
            x, y = line.get_data()
            # FIXME: markers at x[0], y[0] get doubled-up
            if x[0] != x[-1]:
                x = np.append(x, x[0])
                y = np.append(y, y[0])
                line.set_data(x, y)

        def set_varlabels(self, labels):
            self.set_thetagrids(np.degrees(theta), labels)

        def _gen_axes_patch(self):
            # The Axes patch must be centered at (0.5, 0.5) and of radius 0.5
            # in axes coordinates.
            if frame == 'circle':
                return Circle((0.5, 0.5), 0.5)
            elif frame == 'polygon':
                return RegularPolygon((0.5, 0.5), num_vars,
                                      radius=.5, edgecolor="k")
            else:
                raise ValueError("Unknown value for 'frame': %s" % frame)

        def _gen_axes_spines(self):
            if frame == 'circle':
                return super()._gen_axes_spines()
            elif frame == 'polygon':
                # spine_type must be 'left'/'right'/'top'/'bottom'/'circle'.
                spine = Spine(axes=self,
                              spine_type='circle',
                              path=Path.unit_regular_polygon(num_vars))
                # unit_regular_polygon gives a polygon of radius 1 centered at
                # (0, 0) but we want a polygon of radius 0.5 centered at (0.5,
                # 0.5) in axes coordinates.
                spine.set_transform(Affine2D().scale(.5).translate(.5, .5)
                                    + self.transAxes)
                return {'polar': spine}
            else:
                raise ValueError("Unknown value for 'frame': %s" % frame)

    register_projection(RadarAxes)
    return theta

def update_projection(axes, ax, projection='3d', fig=None, varlabels=None):
    if fig is None:
        fig = plt.gcf()
    rows, cols, start, stop = ax.get_subplotspec().get_geometry()
    axes.flat[start].remove()
    axes.flat[start] = fig.add_subplot(rows, cols, start+1, projection=projection)
    if varlabels:
        axes.flat[start].set_varlabels(varlabels)

def radar_plot(subsets,factory_names,factories,df,file_name):
    fig, axs = plt.subplots(figsize=(9, 9), nrows=1, ncols=3, gridspec_kw={'wspace':1})
    for ax, subset, sub_factory in zip(axs.flat,subsets.keys(), factory_names):
        ax.set_title(subset)
        update_projection(axs,ax,sub_factory,fig,subsets[subset])
    for ax, subset,factory in zip(axs.flat,subsets.keys(),factories):
        fns = [np.mean,lambda x:np.percentile(x,10),lambda x:np.percentile(x,25),np.median,lambda x:np.percentile(x,75),lambda x:np.percentile(x,90)]
        for fn in fns:
            sub_data = []
            for each_subset in subsets[subset]:
                sub_data.append(fn(df[[x for x in df.columns if each_subset in x]].values))
            ax.plot(factory,sub_data)
            ax.tick_params(labelsize=6)

    axs.flat[2].legend(['Mean', '10th percentile','Lower Quartile','Median','Upper Quartile', '90th percentile'],loc=(0.9, .95),
                            labelspacing=0.1, fontsize='small')
    fig.savefig(file_name, dpi=300, bbox_inches="tight", pad_inches=0.3)
    plt.close("all")