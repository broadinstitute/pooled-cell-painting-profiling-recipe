"""
Does not respect overwrite.

Loads the per-gene feature-selected profiles output by 6.feature-select
(gene-level only, not guide-level) and plots a UMAP embedding where each
point is a gene, with the negative control gene(s) highlighted.

TODO THIS IS OUTDATED ABOVE AND BELOW

Outputs the following files:
- data_exploration/{plate}_{data_set_name}_{gene|guide}_normalized_{group}_UMAP.png
- data_exploration/{plate}_{data_set_name}_{gene|guide}_normalized_{group}_heatmap.png
- data_exploration/{plate}_{data_set_name}_gene_normalized_{group}_feature_selected_mAP.csv.gz
- data_exploration/{plate}_{data_set_name}_gene_normalized_{group}_feature_selected_mAP_scatterplot.png
- data_exploration/{plate}_{data_set_name}_{gene|guide}_normalized_{group}_feature_selected_{gene}_cosine_similarity.csv.gz
"""

import os
import sys
import glob
import logging
import traceback
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import umap
from copairs import map
from copairs.matching import assign_reference_index, UnpairedException
from sklearn.metrics.pairwise import cosine_similarity
from single_cell_visualization.create_figures import process_figures

recipe_path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(recipe_path, "utils"))
from io_utils import load_configs, read_csvs_with_chunksize, parse_data_set
from plotting_utils import radar_factory, radar_plot


# Above this many genes, color only control/positive-control genes and grey out the rest
MAX_GENES_TO_COLOR = 20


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


def make_heatmap(groupdf, cols, outpath):
    corr = groupdf.set_index(cols)[
        [x for x in groupdf.columns if "Metadata" not in x]
    ].T.corr()
    # Set up the matplotlib figure
    fig, ax = plt.subplots(figsize=(11, 9))

    # Generate a custom diverging colormap
    sns.heatmap(
        corr,
        cmap="vlag",
        vmax=1,
        vmin=-1,
        center=0,
        square=True,
        linewidths=0.5,
        cbar_kws={"shrink": 0.5},
        ax=ax,
    )
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def explore(path_to_defaults_config, path_to_experiment_config):
    print("Starting 7.explore.")
    defaults_config, experiment_config = load_configs(
        path_to_defaults_config, path_to_experiment_config
    )

    # define experiment variables
    control_genes = experiment_config["control_genes"]
    poscon_genes = experiment_config["poscon_genes"]
    data_sets = experiment_config["data_sets"]

    # define defaults variables
    out_root = defaults_config["directory_structure"]["root"]
    profiles_folder = defaults_config["directory_structure"]["profiles"]
    exploration_folder = defaults_config["directory_structure"]["exploration"]
    gene_col = defaults_config["process"]["process_SBS"]["gene_col"]
    guide_col = defaults_config["process"]["process_SBS"]["barcode_col"]
    group = defaults_config["process"]["feature_select"]["group"]

    # Configure logging
    logfolder = os.path.join(out_root, "logs")
    if not os.path.isdir(logfolder):
        os.mkdir(logfolder)
    logging.basicConfig(
        filename=os.path.join(logfolder, "7.explore.log"),
        level=logging.INFO,
    )

    profiles_out = os.path.join(out_root, profiles_folder)
    outdir_exploration = os.path.join(out_root, exploration_folder)
    if not os.path.exists(outdir_exploration):
        os.makedirs(outdir_exploration, exist_ok=True)

    for data_set_name in data_sets.keys():
        printandlog(f"Starting {data_set_name}")
        batch, plate_list, list_plate_well_tuples = parse_data_set(
            data_sets[data_set_name]
        )
        for plate in plate_list:
            for agg in ["gene", "guide"]:
                groupdf = read_csvs_with_chunksize(
                    os.path.join(
                        profiles_out,
                        f"{plate}_{data_set_name}_{agg}_normalized_feature_selected_by{group}.csv.gz",
                    )
                )

                compartments = list(set([x.split('_')[0] for x in groupdf.columns if 'Metadata' not in x]))
                compartments.sort()
                classes = list(set([x.split('_')[1] for x in groupdf.columns if 'Metadata' not in x]))
                classes.sort()
                # Probably fair to assume that if we're measuring anything about a channel, it's its intensity
                channels = list(set([x.split('_')[-1] for x in groupdf.columns if 'Intensity' in x and 'Distance' not in x]))
                channels.sort()
                # setup for radar plots below - TODO to automate getting channel names and lengths in the future
                # or at least make them a passthrough
                radar_compartments = radar_factory(len(compartments), 'compartments', frame='polygon')
                radar_classes = radar_factory(len(classes), 'classes', frame='polygon')
                radar_channels = radar_factory(len(channels), 'channels', frame='polygon')
                subsets = {'Compartments':compartments,
                        'Classes':classes,
                        'Channels':channels}
                factories = [radar_compartments, radar_classes, radar_channels]
                factory_names = ['radar_compartments','radar_classes','radar_channels']

                #
                # Create UMAP embedding - gene and guide maps
                #

                # create color dictionary for consistency in plot
                all_unique_genes = groupdf[f"Metadata_{gene_col}"].unique()
                if len(all_unique_genes) > MAX_GENES_TO_COLOR:
                    # too many genes for a readable legend; only highlight controls
                    highlight_genes = [
                        g
                        for g in dict.fromkeys(list(control_genes) + list(poscon_genes or []))
                        if g in all_unique_genes
                    ]
                    colors = sns.color_palette("husl", len(highlight_genes))
                    gene_palette = dict(zip(highlight_genes, colors))
                    gene_palette["Other"] = "lightgrey"
                    hue_col = "Plot_Group"
                else:
                    colors = sns.color_palette("husl", len(all_unique_genes))
                    gene_palette = dict(zip(all_unique_genes, colors))
                    hue_col = f"Metadata_{gene_col}"

                if agg == "guide":
                    guide_groupdf = groupdf

                feature_cols = [x for x in groupdf.columns if "Metadata" not in x]

                embedding = umap.UMAP().fit_transform(groupdf[feature_cols])
                umap_df = pd.DataFrame(embedding, columns=["UMAP1", "UMAP2"])
                umap_df[f"Metadata_{gene_col}"] = groupdf[f"Metadata_{gene_col}"].values
                if hue_col == "Plot_Group":
                    umap_df[hue_col] = umap_df[f"Metadata_{gene_col}"].where(
                        umap_df[f"Metadata_{gene_col}"].isin(gene_palette), "Other"
                    )

                fig, ax = plt.subplots()
                sns.scatterplot(
                    data=umap_df,
                    x="UMAP1",
                    y="UMAP2",
                    hue=hue_col,
                    palette=gene_palette,
                    ax=ax,
                )
                sns.scatterplot(
                    data=umap_df.loc[
                        umap_df[f"Metadata_{gene_col}"].isin(control_genes)
                    ],
                    x="UMAP1",
                    y="UMAP2",
                    marker="h",
                    edgecolor="black",
                    hue=hue_col,
                    palette=gene_palette,
                    legend=False,
                    ax=ax,
                )
                if poscon_genes:
                    for gene in poscon_genes:
                        sns.scatterplot(
                            data=umap_df.loc[umap_df[f"Metadata_{gene_col}"] == gene],
                            x="UMAP1",
                            y="UMAP2",
                            edgecolor="black",
                            hue=hue_col,
                            palette=gene_palette,
                            marker="*",
                            legend=False,
                            ax=ax,
                        )
                ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1))
                ax.set_title(f"{plate} {data_set_name} {agg} normalized by {group}")
                fig.savefig(
                    os.path.join(
                        outdir_exploration,
                        f"{plate}_{data_set_name}_{agg}_normalized_{group}_UMAP.png",
                    ),
                    dpi=300,
                    bbox_inches="tight",
                )
                plt.close(fig)

                if poscon_genes:
                    for gene in poscon_genes:
                        #
                        # Calculate cosine similarity to positive controls - gene and guide
                        #
                        ref_df = groupdf.loc[groupdf[f"Metadata_{gene_col}"] == gene, :]
                        cov = cosine_similarity(
                            groupdf[feature_cols].values,
                            ref_df[feature_cols].values,
                        )
                        # one column per reference profile (a gene has several guides)
                        if agg == "guide":
                            sim_cols = [
                                f"cosine_similarity_to_{x}"
                                for x in ref_df[f"Metadata_{guide_col}"]
                            ]
                        else:
                            sim_cols = ["cosine_similarity"]
                        cos_sim_df = pd.DataFrame(cov, columns=sim_cols)
                        meta_cols = [f"Metadata_{gene_col}"]
                        if agg == "guide":
                            meta_cols.append(f"Metadata_{guide_col}")
                        cos_sim_df = pd.concat(
                            [groupdf[meta_cols].reset_index(drop=True), cos_sim_df],
                            axis=1,
                        )
                        cos_sim_df.to_csv(
                            os.path.join(
                                outdir_exploration,
                                f"{plate}_{data_set_name}_{agg}_normalized_{group}_feature_selected_{gene}_cosine_similarity.csv.gz",
                            ),
                            index=False,
                        )

                #
                # Create heatmap - gene and guide maps
                #
                if agg == "gene":
                    make_heatmap(
                        groupdf,
                        [f"Metadata_{gene_col}"],
                        os.path.join(
                            outdir_exploration,
                            f"{plate}_{data_set_name}_gene_normalized_{group}_heatmap.png",
                        ),
                    )
                if agg == "guide":
                    make_heatmap(
                        groupdf,
                        [f"Metadata_{gene_col}", f"Metadata_{guide_col}"],
                        os.path.join(
                            outdir_exploration,
                            f"{plate}_{data_set_name}_guide_normalized_{group}_heatmap.png",
                        ),
                    )

                #
                # Create radar plots - gene and guide maps
                #
                if agg == "gene":
                    radar_gene_folder = os.path.join(outdir_exploration,'gene_radar_plots',data_set_name,plate)
                    os.makedirs(radar_gene_folder,exist_ok=True)
                    for eachgene in all_unique_genes:
                        radar_plot(subsets,factory_names,factories, groupdf.query(f"Metadata_{gene_col} == '{eachgene}'"),
                                   os.path.join(radar_gene_folder,f'{eachgene}_radar.png'))

                if agg == "guide":
                    all_unique_guides = groupdf[f"Metadata_{guide_col}"].unique()
                    radar_guide_folder = os.path.join(outdir_exploration,'guide_radar_plots',data_set_name,plate)
                    os.makedirs(radar_guide_folder,exist_ok=True)
                    for eachguide in all_unique_guides:
                        guide_to_gene = groupdf.query(f"Metadata_{guide_col} == '{eachguide}'")[f'Metadata_{gene_col}'].unique()[0]
                        radar_plot(subsets,factory_names,factories,
                                    groupdf.query(f"Metadata_{guide_col} == '{eachguide}'"),
                                    os.path.join(radar_guide_folder,f'{guide_to_gene}_{eachguide}_radar.png'))

                if experiment_config.get('perform_single_cell_vis',False) and agg=='gene':
                    process_figures(path_to_defaults_config,path_to_experiment_config,
                                data_set_name, all_unique_genes,
                                agg,'representative',object_root=experiment_config['file_location'], fast=True,
                                bc_nuclei=False, n_cells=10)

            #
            # Calculate mAP for phenotypic ACTIVITY (can be distinguished from negcon) - guide only
            #
            df_activity = guide_groupdf.copy(deep=True).dropna()
            df_activity = df_activity.loc[
                :, df_activity.nunique() > 1
            ]  # remove constant columns

            # make default value equal to row index
            reference_col = "Metadata_reference_index"

            df_activity = assign_reference_index(
                df_activity,
                f"Metadata_{gene_col} in {list(control_genes)}",  # condition to get reference profiles (neg controls)
                reference_col=reference_col,
                default_value=-1,
            )

            # positive pairs are replicates of the same treatment
            # negative pairs are replicates of different treatments
            pos_sameby = [f"Metadata_{gene_col}", "Metadata_reference_index"]
            pos_diffby = []
            neg_sameby = []
            neg_diffby = [f"Metadata_{gene_col}", "Metadata_reference_index"]

            metadata = df_activity.filter(regex="^Metadata")
            profiles = df_activity.filter(regex="^(?!Metadata)").values
            try:
                replicate_aps = map.average_precision(
                    metadata, profiles, pos_sameby, pos_diffby, neg_sameby, neg_diffby
                )
                replicate_maps = map.mean_average_precision(
                    replicate_aps, pos_sameby, null_size=10000, threshold=0.05, seed=0
                )
                replicate_maps["-log10(p-value)"] = -replicate_maps[
                    "corrected_p_value"
                ].apply(np.log10)

                # Output mAP results, sorted by mAP
                df = replicate_maps.reset_index().sort_values(by="mean_average_precision")
                df.to_csv(
                    os.path.join(
                        outdir_exploration,
                        f"{plate}_{data_set_name}_guide_normalized_{group}_feature_selected_mAP_activity.csv.gz",
                    ),
                    index=False,
                )

                # Plot mAP results
                fig, ax = plt.subplots()
                sns.scatterplot(
                    data=df,
                    x="mean_average_precision",
                    y="-log10(p-value)",
                    ax=ax,
                )
                if poscon_genes:
                    legend_elements = []
                    for gene in poscon_genes:
                        sns.scatterplot(
                            data=df.loc[df[f"Metadata_{gene_col}"] == gene],
                            x="mean_average_precision",
                            y="-log10(p-value)",
                            edgecolor="black",
                            marker="^",
                            legend=False,
                            ax=ax,
                        )
                        legend_elements += [
                            Line2D(
                                [0],
                                [0],
                                marker="^",
                                color="tab:blue",
                                label=gene,
                                markersize=5,
                                lw=0,
                            )
                        ]
                    ax.legend(handles=legend_elements, loc="best")
                ax.set_title(f"{plate} {data_set_name} phenotypic activity, guide normalized by {group}")
                outpath = os.path.join(
                    outdir_exploration,
                    f"{plate}_{data_set_name}_guide_normalized_{group}_feature_selected_mAP_activity_scatterplot.png",
                )
                fig.savefig(outpath, dpi=300, bbox_inches="tight")
                plt.close(fig)
            except UnpairedException:
                print(f"No replicate pairs found for plate {plate} in data set {data_set_name} for phenotypic activity mAP")

            #
            # Calculate mAP for phenotypic DISTINCTIVENESS (can be distinguished from other bio) - guide only
            #
            df_distinctiveness = guide_groupdf.copy(deep=True).dropna()
            df_distinctiveness = df_distinctiveness.loc[
                :, df_distinctiveness.nunique() > 1
            ]  # remove constant columns

            # make default value equal to row index
            df_distinctiveness["Metadata_reference_index"] = df_distinctiveness.index
            # make index equal to -1 for all treatment replicates (non-DMSO)
            df_distinctiveness.loc[
                ~(df_distinctiveness[f"Metadata_{gene_col}"].isin(control_genes)),
                "Metadata_reference_index",
            ] = -1
            df_distinctiveness.insert(
                0,
                "Metadata_reference_index",
                df_distinctiveness.pop("Metadata_reference_index"),
            )

            # positive pairs are replicates of the same treatment
            # negative pairs are replicates of different treatments
            pos_sameby = [f"Metadata_{gene_col}", "Metadata_reference_index"]
            pos_diffby = []
            neg_sameby = []
            neg_diffby = [f"Metadata_{gene_col}", "Metadata_reference_index"]

            metadata = df_distinctiveness.filter(regex="^Metadata")
            profiles = df_distinctiveness.filter(regex="^(?!Metadata)").values
            try:
                replicate_aps = map.average_precision(
                    metadata, profiles, pos_sameby, pos_diffby, neg_sameby, neg_diffby
                )
                replicate_maps = map.mean_average_precision(
                    replicate_aps, pos_sameby, null_size=10000, threshold=0.05, seed=0
                )
                replicate_maps["-log10(p-value)"] = -replicate_maps[
                    "corrected_p_value"
                ].apply(np.log10)

                # Output mAP results, sorted by mAP
                df = replicate_maps.reset_index().sort_values(by="mean_average_precision")
                df.to_csv(
                    os.path.join(
                        outdir_exploration,
                        f"{plate}_{data_set_name}_guide_normalized_{group}_feature_selected_mAP_distinctiveness.csv.gz",
                    ),
                    index=False,
                )

                # Plot mAP results
                fig, ax = plt.subplots()
                sns.scatterplot(
                    data=df,
                    x="mean_average_precision",
                    y="-log10(p-value)",
                    ax=ax,
                )
                if poscon_genes:
                    legend_elements = []
                    for gene in poscon_genes:
                        sns.scatterplot(
                            data=df.loc[df[f"Metadata_{gene_col}"] == gene],
                            x="mean_average_precision",
                            y="-log10(p-value)",
                            edgecolor="black",
                            marker="^",
                            legend=False,
                            ax=ax,
                        )
                        legend_elements += [
                            Line2D(
                                [0],
                                [0],
                                marker="^",
                                color="tab:blue",
                                label=gene,
                                markersize=5,
                                lw=0,
                            )
                        ]
                    ax.legend(handles=legend_elements, loc="best")
                ax.set_title(f"{plate} {data_set_name} phenotypic distinctiveness, guide normalized by {group}")
                outpath = os.path.join(
                    outdir_exploration,
                    f"{plate}_{data_set_name}_guide_normalized_{group}_feature_selected_mAP_distinctiveness_scatterplot.png",
                )
                fig.savefig(outpath, dpi=300, bbox_inches="tight")
                plt.close(fig)
            except UnpairedException:
                print(f"No replicate pairs found for plate {plate} in data set {data_set_name} for phenotypic distinctiveness mAP")

    printandlog("Finished 7.explore.")


#################################
# MAIN USER INTERACTION
#################################

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Pass paths to defaults config and experiment config.")
        sys.exit()
    path_to_defaults_config = sys.argv[1]
    path_to_experiment_config = sys.argv[2]
    explore(path_to_defaults_config, path_to_experiment_config)
