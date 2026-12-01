"""
Does not allow for selection of overwrite.

Outputs the following files:
- {single_cell}/{plate}_alignments_{data_set_name}.csv
- {figures}/plate_layout_cells_count_{data_set_name}.png
- {figures}/plate_layout_percent_confluent_{data_set_name}.png
- {figures}/plate_layout_image_stack_alignment_{data_set_name}.png
- {figures}/plate_layout_compartment_threshold_{compartment}_{data_set_name}.png
- {figures}/Image_Focus_{data_set_name}.png
- {figures}/Image_Saturation_phenotyping_{data_set_name}.png
- {figures}/Image_Saturation_SBS_{data_set_name}.png
- summary_data/Inferred_Empty_Sites_{data_set_name}.csv
- summary_data/Sites_With_Confluent_Regions_{data_set_name}.csv
- summary_data/Sites_With_Saturation_{data_set_name}.csv
"""

import json
import os
import sys
import logging
import traceback
import math
import pandas as pd
import seaborn.objects as so
import matplotlib.pyplot as plt


recipe_path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(recipe_path, "utils"))
from io_utils import (
    load_configs,
    parse_data_set,
    read_csvs_with_chunksize,
    site_folders_for_plate_well,
)
from plotting_utils import make_loc_df, make_plate_layout_plots, apply_margin_titles

def printandlog(msg, type="info"):
    print(msg)
    if type == "warning":
        logging.warning(msg)
    else:
        logging.info(msg)


def handle_excepthook(exc_type, exc_value, exc_traceback):
    logging.error("Uncaught exception", exc_info=(exc_type, exc_value, exc_traceback))
    traceback_details = "\n".join(traceback.extract_tb(exc_traceback).format())
    print(f"Uncaught Exception: {traceback_details}")


sys.excepthook = handle_excepthook


def is_header_only_csv(file):
    """True if the file exists, has a header, and no data rows."""
    try:
        return len(pd.read_csv(file, nrows=1)) == 0
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return False


def fail_site(plate_well_site_folder, file, allowed_skip_counter, allowed_skips):
    printandlog(
        f"Skipped {plate_well_site_folder}. Couldn't find or load necessary columns from {file}",
        type="warning",
    )
    allowed_skip_counter += 1
    printandlog(
        f"Now at {allowed_skip_counter} sites skipped from errors.",
        type="warning",
    )
    if allowed_skips <= allowed_skip_counter:
        printandlog(
            f"Allowed skip limit of {allowed_skips} reached. Stopping 0.image-qc.",
            type="warning",
        )
        sys.exit(1)
    else:
        return allowed_skip_counter


def write_inferred_empty_sites(
    inferred_empty_sites, out_root, data_folder, data_set_name, infer_empty_sites
):
    inferred_empty_sites_file = os.path.join(
        out_root,
        data_folder,
        f"Inferred_Empty_Sites_{data_set_name}.csv",
    )
    if inferred_empty_sites:
        inferred_empty_sites_df = pd.DataFrame(
            inferred_empty_sites, columns=["Inferred_Empty_Site_Folder"]
        )
        inferred_empty_sites_df.to_csv(inferred_empty_sites_file, index=False)
    else:
        if infer_empty_sites and os.path.exists(inferred_empty_sites_file):
            # remove stale file from a previous run so later steps don't skip sites that have data
            os.remove(inferred_empty_sites_file)
            printandlog(
                f"No inferred empty sites in {data_set_name}. Removed existing {inferred_empty_sites_file}."
            )


def make_intensity_plot(images_df, cols, outpath):
    df = images_df.set_index(["Metadata_Identifier", "Metadata_Site", "Metadata_Well"])[
        cols
    ]
    df.columns = df.columns.str.replace("ImageQuality_", "")
    df.columns = df.columns.str.split("_", n=1, expand=True)
    df = df.stack(level=1, future_stack=True)
    df = df.reset_index().rename(columns={"level_3": "Channel"})
    wells = sorted(df["Metadata_Well"].unique())
    channels = sorted(df["Channel"].unique())
    fig = plt.figure(figsize=(len(wells) * 3, len(channels) * 3))
    (
        so.Plot(df, x="PercentMaximal", y="StdIntensity", text="Metadata_Site")
        .facet(col="Metadata_Well", row="Channel", order={"col": wells, "row": channels})
        .share(y="row")
        .add(so.Text())
        .label(
            y="Percent Image Saturated",
            x="StdDev of Intensity\n(unusally bright spots)",
        )
    ).on(fig).theme({"axes.facecolor": "w", "axes.edgecolor": "black"}).plot()
    for ax in fig.axes:
        ax.set_box_aspect(1)
    apply_margin_titles(fig, wells, channels)
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_sbs_intensity_plot(images_df, image_df_columns, cycles, outpath):
    cycle_order = sorted(cycles, key=int)
    dfs = []
    for cycle in cycle_order:
        cols = [
            x
            for x in image_df_columns
            if "ImageQuality_StdIntensity_" in x and f"Cycle{cycle}" in x
        ] + [
            x
            for x in image_df_columns
            if "ImageQuality_PercentMaximal_" in x and f"Cycle{cycle}" in x
        ]
        df = images_df.set_index(
            ["Metadata_Identifier", "Metadata_Site", "Metadata_Well"]
        )[cols]
        df.columns = df.columns.str.replace("ImageQuality_", "").str.replace(
            f"Cycle{cycle}_", ""
        )
        df.columns = df.columns.str.split("_", n=1, expand=True)
        df = df.stack(level=1, future_stack=True)
        df = df.reset_index().rename(columns={"level_3": "Channel"})
        df["Cycle"] = cycle
        dfs.append(df)
    df = pd.concat(dfs, ignore_index=True)

    wells = sorted(df["Metadata_Well"].unique())
    channels = sorted(df["Channel"].unique())
    df["Well_Channel"] = df["Metadata_Well"] + " - " + df["Channel"]
    row_order = [f"{well} - {channel}" for well in wells for channel in channels]

    fig = plt.figure(figsize=(len(cycle_order) * 3, len(row_order) * 3))
    (
        so.Plot(df, x="PercentMaximal", y="StdIntensity", text="Metadata_Site")
        .facet(col="Cycle", row="Well_Channel", order={"col": cycle_order, "row": row_order})
        .share(y="row")
        .add(so.Text())
        .label(
            y="Percent Image Saturated",
            x="StdDev of Intensity\n(unusally bright spots)",
        )
    ).on(fig).theme({"axes.facecolor": "w", "axes.edgecolor": "black"}).plot()
    for ax in fig.axes:
        ax.set_box_aspect(1)
    apply_margin_titles(fig, [f"Cycle {cycle}" for cycle in cycle_order], row_order)
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)

def infer_pheno_chans(image_df_columns):
    pheno_chans = []
    for col in image_df_columns:
        if "Align_Xshift_" in col and "Cycle" not in col:
            chan = col.split("Align_Xshift_")[1]
            pheno_chans.append(chan)
    if len(pheno_chans) == 0:
        for col in image_df_columns:
            if "Granularity_1_" in col and "Cycle" not in col:
                chan = col.split("Granularity_1_")[1]
                pheno_chans.append(chan)
    # remove 'AlignedRed' - default name in alignment module, not a real channel
    pheno_chans = [chan for chan in pheno_chans if chan != "AlignedRed"]
    return pheno_chans


def process_qc(path_to_defaults_config, path_to_experiment_config):
    print("Started 0.image-qc.")
    defaults_config, experiment_config = load_configs(
        path_to_defaults_config, path_to_experiment_config
    )

    # define experiment variables
    file_location = experiment_config["file_location"]
    data_sets = experiment_config["data_sets"]
    compartments = experiment_config["compartments"]

    # define defaults variables
    out_root = defaults_config["directory_structure"]["root"]
    data_folder = defaults_config["directory_structure"]["data"]
    single_cell = defaults_config["directory_structure"]["single_cell"]
    figures_folder = defaults_config["directory_structure"]["figures"]
    allowed_skips = defaults_config["process"]["qc"]["allowed_skips"]
    infer_empty_sites = defaults_config["process"]["qc"]["infer_empty_sites"]
    stack_alignment_chans = defaults_config["process"]["qc"]["stack_alignment_chans"]

    # Configure logging
    logfolder = os.path.join(out_root, "logs")
    if not os.path.isdir(logfolder):
        os.mkdir(logfolder)
    logging.basicConfig(
        filename=os.path.join(logfolder, "0.image-qc.log"),
        level=logging.INFO,
    )

    outdir_figs = os.path.join(out_root, figures_folder)
    if not os.path.exists(outdir_figs):
        os.makedirs(outdir_figs, exist_ok=True)
    outdir_data = os.path.join(out_root, data_folder)
    if not os.path.exists(outdir_data):
        os.makedirs(outdir_data, exist_ok=True)
    outdir_single_cell = os.path.join(out_root, single_cell)
    if not os.path.exists(outdir_single_cell):
        os.makedirs(outdir_single_cell, exist_ok=True)

    allowed_skip_counter = 0
    inferred_pheno_chans_dict = {}
    image_heights = set()
    image_widths = set()
    for data_set_name in data_sets.keys():
        printandlog(f"Starting {data_set_name}")
        batch, plate_list, list_plate_well_tuples = parse_data_set(
            data_sets[data_set_name]
        )
        try:
            folderlist = os.listdir(os.path.join(file_location, batch))
        except:
            printandlog(
                f"Failed to find list of folders in {os.path.join(file_location, batch)}. Likely need to correct file_location in config. Skipping {data_set_name}.",
                type="warning",
            )
            continue
        inferred_empty_sites = []
        inferred_pheno_chans = set()
        all_image_dfs = []
        for plate in plate_list:
            all_align_dfs = []
            for plate_well_tuple in [x for x in list_plate_well_tuples if plate in x]:
                well = plate_well_tuple[1]
                usefolders = site_folders_for_plate_well(folderlist, plate, well)
                printandlog(f"Now processing {data_set_name}: {batch}, {plate}, {well}")
                printandlog(f"{len(usefolders)} site folders to process")

                for plate_well_site_folder in usefolders:
                    site = plate_well_site_folder.rsplit("-", 1)[1]
                    try:
                        image_file = os.path.join(
                            file_location,
                            batch,
                            plate_well_site_folder,
                            "Image.csv",
                        )
                        image_df = read_csvs_with_chunksize(image_file)
                        inferred_pheno_chans.update(infer_pheno_chans(image_df.columns))
                        image_heights.update(image_df[[x for x in image_df.columns if "Height_" in x and "Cycle" not in x]].to_numpy().ravel())
                        image_widths.update(image_df[[x for x in image_df.columns if "Width_" in x and "Cycle" not in x]].to_numpy().ravel())
                        keep_cols = (
                            ["Count_Cells", "Math_PercentConfluent"]
                            + [
                                x
                                for x in image_df.columns
                                if stack_alignment_chans[0] in x
                                and stack_alignment_chans[1] in x
                                and "Correlation_Correlation_" in x
                            ]
                            + [
                                x
                                for x in image_df.columns
                                if "Threshold_FinalThreshold_" in x
                            ]
                            + [
                                x
                                for x in image_df.columns
                                if "ImageQuality_PowerLogLogSlope_" in x
                                and "Cycle" not in x
                            ]
                            + [
                                x
                                for x in image_df.columns
                                if "ImageQuality_PercentMaximal_" in x
                            ]
                            + [
                                x
                                for x in image_df.columns
                                if "ImageQuality_StdIntensity_" in x
                            ]
                            + [x for x in image_df.columns if "Align_" in x]
                        )
                        image_df = (
                            image_df[keep_cols]
                            .assign(
                                Metadata_Batch=batch,
                                Metadata_Plate=plate,
                                Metadata_Well=well,
                                Metadata_Site=site,
                                Metadata_Identifier=f"{batch}-{plate}-{well}-{site}",
                                Metadata_Dataset_Split=data_set_name,
                            )
                            .astype({"Metadata_Site": int})
                        )

                        # Collate all image alignment for by-gene output
                        all_align_dfs.append(
                            image_df[
                                [x for x in image_df.columns if "Align_" in x]
                                + [x for x in image_df.columns if "Metadata" in x]
                            ]
                        )
                        # Collate all per-site Image.csv's for data visualization
                        all_image_dfs.append(image_df)
                    except:
                        if infer_empty_sites:
                            parent_compartment_file = image_file.replace("Image", compartments[0])
                            if not is_header_only_csv(parent_compartment_file):
                                allowed_skip_counter = fail_site(
                                    plate_well_site_folder,
                                    image_file,
                                    allowed_skip_counter,
                                    allowed_skips,
                                )
                                continue
                            else:
                                printandlog(
                                    f"Inferred empty site at {plate_well_site_folder}. Continuing without counting as error."
                                )
                                inferred_empty_sites.append(plate_well_site_folder)
                                continue
                        else:
                            allowed_skip_counter = fail_site(
                                plate_well_site_folder,
                                image_file,
                                allowed_skip_counter,
                                allowed_skips,
                            )
                            continue

            # Save Alignment_* columns by plate for by-gene output of normalized profiles
            outfile = os.path.join(
                outdir_single_cell, f"{plate}_alignments_{data_set_name}.csv"
            )
            if all_align_dfs:
                pd.concat(all_align_dfs).to_csv(outfile, index=False)
            else:
                printandlog(
                    f"No sites with image data for {plate} in {data_set_name}. Not writing {outfile}.",
                    type="warning",
                )

        if not all_image_dfs:
            printandlog(
                f"No sites with image data in {data_set_name}. Skipping plots and summary files.",
                type="warning",
            )
            write_inferred_empty_sites(
                inferred_empty_sites,
                out_root,
                data_folder,
                data_set_name,
                infer_empty_sites,
            )
            continue

        # Add in x, y coordinates to images_df for plotting
        images_df = pd.concat(all_image_dfs)

        sites_per_image_grid_side = int(
            math.ceil(math.sqrt(images_df["Metadata_Site"].astype(int).max()))
        )
        loc_df = make_loc_df(sites_per_image_grid_side)

        images_df = images_df.merge(loc_df, on="Metadata_Site")

        # Plot Cell Count plate layout visualization
        try:
            outpath = os.path.join(
                outdir_figs, f"plate_layout_cells_count_{data_set_name}.png"
            )
            make_plate_layout_plots(
                images_df, "Count_Cells", "Cell Count", outpath, legend=True
            )
        except:
            printandlog(f"Failed to create Cell Count plot for {data_set_name}")

        # Plot confluent regions plate layout visualization
        try:
            if not (images_df["Math_PercentConfluent"] > 0).any():
                printandlog(
                    f"Skipped confluent regions plot for {data_set_name} because there were no confluent regions"
                )
            else:
                outpath = os.path.join(
                    outdir_figs, f"plate_layout_percent_confluent_{data_set_name}.png"
                )
                make_plate_layout_plots(
                    images_df, "Math_PercentConfluent", "Percent Confluent Regions", outpath, legend=True
                )
        except Exception as e:
            printandlog(
                f"Failed to create confluent regions plot for {data_set_name}: {e!r}"
            )

        # Plot image stack alignment plate layout visualization
        try:
            outpath = os.path.join(
                outdir_figs, f"plate_layout_image_stack_alignment_{data_set_name}.png"
            )
            stack_alignment_cols = [
                x for x in images_df.columns if "Correlation_Correlation_" in x
            ]
            if not stack_alignment_cols:
                printandlog(
                    f"No correlations measured between {stack_alignment_chans} found. Skipping image stack alignment plot for {data_set_name}."
                )
            else:
                stack_alignment_col = stack_alignment_cols[0]
                make_plate_layout_plots(
                    images_df,
                    stack_alignment_col,
                    "Correlation between SBS and Phenotyping",
                    outpath,
                    legend=True,
                )
        except Exception as e:
            printandlog(
                f"Failed to create image stack alignment plot for {data_set_name}: {e!r}"
            )

        # Plot compartment thresholds plate layout visualization
        for compartment in compartments:
            try:
                outpath = os.path.join(
                    outdir_figs,
                    f"plate_layout_compartment_threshold_{compartment}_{data_set_name}.png",
                )
                # column will typically be "Threshold_FinalThreshold_{compartment}" but this allows for more complicated object finding naming workflows
                threshcol = [x for x in images_df.columns if "Threshold_FinalThreshold_" in x and compartment in x][0]
                make_plate_layout_plots(
                    images_df,
                    threshcol,
                    f"{compartment} threshold",
                    outpath,
                    legend=True,
                )
            except:
                # Cytoplasm is typically from IdentifyTertiaryObjects
                if compartment.lower() != 'cytoplasm':
                    printandlog(
                        f"Failed to create compartment threshold plot for {compartment} in {data_set_name}"
                    )
                    printandlog(
                        f"Failure is expected for compartments defined outside of IdentifyPrimaryObjects and IdentifySecondaryObjects modules.",
                    )

        # Power Log Log Slope on Cell Painting images (proxy for focus)
        # Any point too high or too low may have focus issues
        try:
            df = images_df.set_index(
                [
                    "Metadata_Identifier",
                    "Metadata_Plate",
                    "Metadata_Site",
                    "Metadata_Well",
                ]
            )[[x for x in images_df.columns if "ImageQuality_PowerLogLogSlope_" in x]]
            df.columns = df.columns.str.replace("ImageQuality_", "")
            df.columns = df.columns.str.split("_", n=1, expand=True)
            df = df.stack(level=1, future_stack=True)
            df = df.reset_index().rename(columns={"level_4": "Channel"})
            df["Plate|Well"] = (
                df["Metadata_Plate"] + "|" + df["Metadata_Well"].astype(str)
            )
            outpath = os.path.join(outdir_figs, f"Image_Focus_{data_set_name}.png")
            channels = sorted(df["Channel"].unique())
            platewells = sorted(df["Plate|Well"].unique())
            fig = plt.figure(figsize=(len(channels) * 3, len(platewells) * 3))
            (
                so.Plot(
                    df,
                    x="Metadata_Site",
                    y="PowerLogLogSlope",
                    text="Metadata_Site",
                )
                .facet(
                    row="Plate|Well",
                    col="Channel",
                    order={"row": platewells, "col": channels},
                )
                .add(so.Text())
            ).on(fig).theme({"axes.facecolor": "w", "axes.edgecolor": "black"}).plot()
            for ax in fig.axes:
                ax.set_box_aspect(1)
                ax.set_xlabel("")
                ax.set_ylabel("")
            apply_margin_titles(fig, channels, platewells)
            fig.supxlabel("site")
            fig.supylabel("PowerLogLogSlope")
            fig.savefig(outpath, dpi=300, bbox_inches="tight")
            plt.close(fig)
        except:
            printandlog(f"Failed to create Power Log Log Slope plot in {data_set_name}")

        # Create list of sites with confluent regions
        try:
            confluent_df = images_df.loc[images_df["Math_PercentConfluent"] > 0][
                ["Math_PercentConfluent", "Metadata_Identifier"]
            ].sort_values(by=["Metadata_Identifier"])
            if len(confluent_df) > 0:
                confluent_df.to_csv(
                    os.path.join(
                        out_root,
                        data_folder,
                        f"Sites_With_Confluent_Regions_{data_set_name}.csv",
                    ),
                    index=False,
                )
        except:
            printandlog(f"Failed to create confluent regions .csv for {data_set_name}")

        # Outputs list of sites that are saturated in any channel
        # Cell Painting images use >1% saturated, Barcoding images uses >.2% saturated
        try:
            sat_SBS_df = images_df[
                [
                    x
                    for x in images_df.columns
                    if "ImageQuality_PercentMaximal_" in x and "Cycle" in x
                ]
                + ["Metadata_Identifier"]
            ].set_index("Metadata_Identifier")
            SBS_sat_list = (
                sat_SBS_df.loc[(sat_SBS_df > 0.002).any(axis=1)]
                .reset_index()["Metadata_Identifier"]
                .tolist()
            )
            sat_SBS_df = pd.DataFrame(
                columns=["Metadata_Identifier", "SBS_saturated"],
                data=list(zip(SBS_sat_list, ["Fails"] * len(SBS_sat_list))),
            )

            sat_phenotype_df = images_df[
                [
                    x
                    for x in images_df.columns
                    if "ImageQuality_PercentMaximal_" in x and "Cycle" not in x
                ]
                + ["Metadata_Identifier"]
            ].set_index("Metadata_Identifier")
            phenotype_sat_list = (
                sat_phenotype_df.loc[(sat_phenotype_df > 0.01).any(axis=1)]
                .reset_index()["Metadata_Identifier"]
                .tolist()
            )
            sat_phenotype_df = pd.DataFrame(
                columns=["Metadata_Identifier", "Phenotyping_saturated"],
                data=list(zip(phenotype_sat_list, ["Fails"] * len(phenotype_sat_list))),
            )

            sat_df = sat_SBS_df.merge(
                sat_phenotype_df, on="Metadata_Identifier", how="outer"
            )
            sat_df["Phenotyping_saturated"] = sat_df["Phenotyping_saturated"].fillna(
                "Passes"
            )
            sat_df["SBS_saturated"] = sat_df["SBS_saturated"].fillna("Passes")

            if len(sat_df.index) > 0:
                sat_df.to_csv(
                    os.path.join(
                        out_root,
                        data_folder,
                        f"Sites_With_Saturation_{data_set_name}.csv",
                    ),
                    index=False,
                )
        except:
            printandlog(f"Failed to create saturated sites .csv for {data_set_name}")

        # Plot image intensity plots
        try:
            if len(sat_phenotype_df) > 0:
                try:
                    cols = [
                        x
                        for x in images_df.columns
                        if "ImageQuality_StdIntensity_" in x and "Cycle" not in x
                    ] + [
                        x
                        for x in images_df.columns
                        if "ImageQuality_PercentMaximal_" in x and "Cycle" not in x
                    ]
                    outpath = os.path.join(
                        outdir_figs, f"Image_Saturation_phenotyping_{data_set_name}.png"
                    )
                    make_intensity_plot(images_df, cols, outpath)
                except:
                    printandlog(
                        f"Failed to create phenotyping image intensity plot in {data_set_name}"
                    )
        except:
            printandlog(
                f"Failed to create phenotyping image intensity plot in {data_set_name}"
            )
        try:
            if len(sat_SBS_df) > 0:
                try:
                    cycles = list(set([
                        x.split("Cycle")[1].split("_")[0]
                        for x in images_df.columns
                        if "ImageQuality_StdIntensity_Cycle" in x
                    ]))
                    outpath = os.path.join(
                        outdir_figs,
                        f"Image_Saturation_SBS_{data_set_name}.png",
                    )
                    make_sbs_intensity_plot(
                        images_df, images_df.columns, cycles, outpath
                    )
                except:
                    printandlog(
                        f"Failed to create SBS image intensity plots in {data_set_name}"
                    )
        except:
            printandlog(
                f"Failed to create SBS image intensity plots in {data_set_name}"
            )

        write_inferred_empty_sites(
            inferred_empty_sites, out_root, data_folder, data_set_name, infer_empty_sites
        )

        inferred_pheno_chans_dict[data_set_name] = inferred_pheno_chans

    # Save metadata for image visualization
    # check if all inferred pheno channels are the same across data sets
    channel_sets = [set(v) for v in inferred_pheno_chans_dict.values()]
    assert (
        len({frozenset(s) for s in channel_sets}) <= 1
    ), "Inferred phenotyping channels differ across data sets. Please check the Image.csv files."
    pheno_chans = sorted(channel_sets[0]) if channel_sets else []

    assert (
        len(image_heights) == 1 and len(image_widths) == 1
    ), "Image heights or widths differ across sites. Please check the Image.csv files."

    vis_metadata = {
        "inferred_phenotyping_channels": pheno_chans,
        "image_height": int(next(iter(image_heights))) if image_heights else None,
        "image_width": int(next(iter(image_widths))) if image_widths else None,
    }
    if len(pheno_chans) > 0:
        vis_file = os.path.join(
            out_root,
            data_folder,
            f"Visualization_metadata.json",
        )
        with open(vis_file, "w") as f:
            json.dump(vis_metadata, f)

    print("Finished 0.image-qc.")


#################################
# MAIN USER INTERACTION
#################################

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Pass paths to defaults config and experiment config.")
        sys.exit()
    path_to_defaults_config = sys.argv[1]
    path_to_experiment_config = sys.argv[2]
    process_qc(path_to_defaults_config, path_to_experiment_config)
