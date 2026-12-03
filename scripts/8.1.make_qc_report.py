# /// script
# requires-python = ">=3.13"
# dependencies = [
#     "marimo>=0.25.2",
#     "matplotlib==3.11.2",
#     "numpy==2.5.4",
#     "pandas==3.1.1",
# ]
# ///

import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    #The below is hacky, but as far as I can tell, sandboxed html export doesn't obey other way of setting (env variable, script, etc)
    mo._runtime.context.get_context().marimo_config.runtime.output_max_bytes = 10000000000000000000
    return (mo,)


@app.cell
def _():
    import os
    import matplotlib.pyplot as plt
    import pandas as pd
    import numpy as np
    import json
    import glob
    import sys
    import math
    import urllib
    import textwrap

    return glob, json, math, os, pd, sys, textwrap, urllib


@app.cell
def _(json, mo, os, read_public_file):
    public_root = os.path.join(mo.notebook_location(),'public')
    data_sets_loader = read_public_file('data_sets.json')
    exp_config = json.loads(data_sets_loader)
    experiment_list = list(exp_config.keys())
    if "interactive" not in mo.cli_args().keys() or mo.cli_args().get("interactive") == True:
        interactive = True
    else:
        interactive = False
    return exp_config, experiment_list, interactive, public_root


@app.cell
def _(mo, sys, urllib):
    # with thanks to https://github.com/marimo-team/marimo/pull/12039/
    def read_public_file(name: str) -> bytes:
        location = mo.notebook_location() / "public" / name
        if sys.platform == "emscripten":
            # Running in WebAssembly: `location` is a URL.
            with urllib.request.urlopen(str(location)) as response:
                return response.read()
        # Running locally: `location` is a path on disk.
        return location.read_bytes()

    return (read_public_file,)


@app.cell
def _(exp, interactive, mo):
    if interactive:
        header = mo.md("""
    # OPS Experimental Results Explorer v0.2

    Broad Institute Imaging Platform, 2026

    ## Choose the sub-experiment:
    """)
    else:
        header = mo.md(f"""
    # OPS Experimental Results Report v0.2

    Broad Institute Imaging Platform, 2026

    ## Results for sub-experiment {exp} below. 
    *Note that the interactive report (runnable with UV or pixi) contains more plots than this static view.*
    """)
    header


@app.cell
def _(experiment_list, interactive, mo):
    exp_el = mo.ui.dropdown(options = experiment_list, value = mo.cli_args().get("experiment") or experiment_list[0], label = "Choose the sub-experiment to view. Note not all outputs are subdivided by experiment.")
    if interactive:
        exp_el_to_show = exp_el
    else:
        exp_el_to_show = mo.md("")
    exp_el_to_show
    return (exp_el,)


@app.cell
def _(exp_config, exp_el, mo):
    exp = exp_el.value
    batch_list = list(exp_config[exp].keys())
    if len(batch_list) >1:
        batch_el = mo.ui.dropdown(options = batch_list, value = batch_list[0], label = "Choose the batch of the experiment. Note not all outputs are subdivided by batch.")
        batch_el
    return batch_el, batch_list, exp


@app.cell
def _(batch_el, batch_list, exp, exp_config, mo):
    if len(batch_list) >1:
        batch = batch_el.value
    else:
        batch = batch_list[0]

    plate_list = list(exp_config[exp][batch].keys())
    if len(plate_list) >1:
        plate_el = mo.ui.dropdown(options = plate_list, value = plate_list[0], label = "Choose the batch of the experiment. Note not all outputs are subdivided by plates.")
        plate_el
    return batch, plate_el, plate_list


@app.cell
def _(batch, exp, exp_config, plate_el, plate_list):
    if len(plate_list) >1:
        plate = plate_el.value
    else:
        plate = plate_list[0]
    well_list = exp_config[exp][batch][plate]
    return plate, well_list


@app.cell
def _(mo):
    mo.md("""
    ## Profiling stats
    """)


@app.cell
def _(json, read_public_file):
    control_genes = json.loads(read_public_file('control_genes.json'))
    return (control_genes,)


@app.cell
def _(mo):
    sig_slider = mo.ui.slider(start=1, stop=20, step=1,value=5, label="Choose the absolute value of feature deviations that should be used to say a gene has a phenotype")
    return (sig_slider,)


@app.cell
def _(gene_df, mAP_df, mo, sig_slider, os, mAP_df_path, control_genes):
    def count_sig_genes(gene_df, abs_level = 5):
        do_sig = []
        dont_sig = []
        # negative controls (control_genes in the experiment config) are not tested for significance
        gene_df = gene_df.loc[
            ~gene_df['Metadata_Barcode_MatchedTo_GeneCode'].isin(control_genes)
        ].reset_index(drop=True)
        for row in range(gene_df.shape[0]):
            if gene_df.loc[row][[x for x in gene_df.columns if "Metadata" not in x]].max() > abs_level:
                do_sig.append(gene_df.loc[row]['Metadata_Barcode_MatchedTo_GeneCode'])
            elif gene_df.loc[row][[x for x in gene_df.columns if "Metadata" not in x]].min() < -abs_level:
                do_sig.append(gene_df.loc[row]['Metadata_Barcode_MatchedTo_GeneCode'])
            else:
                dont_sig.append(gene_df.loc[row]['Metadata_Barcode_MatchedTo_GeneCode'])
        return(do_sig, dont_sig)



    sig, no_sig = count_sig_genes(gene_df, abs_level=sig_slider.value)
    #do

    if not os.path.exists(mAP_df_path):
        mAP_string = "No mAP outputs were detected - possibly they were not run, or COULD NOT be run due to lack of pairs to test. Please check your data for more in"
    else:
        mAP_string = '<br><br>'.join(
            [f"In this experiment {int(mAP_df['below_corrected_p'].sum())} genes (of {mAP_df.shape[0]} tested) pass the strictest mAP threshold (a measure of overall profile strength).",
            "The list of genes that pass the strictest mAP threshold:",
            f"{', '.join(sorted(list(mAP_df.query('below_corrected_p == True')['Metadata_Barcode_MatchedTo_GeneCode'])))}",
            "The list of genes that do not pass the strictest mAP threshold:",
            f"{', '.join(sorted(list(mAP_df.query('below_corrected_p != True')['Metadata_Barcode_MatchedTo_GeneCode'])))}"
            ]
        )
    mo.md(f"""
    **mAP activity for hit detection:**

    {mAP_string}

    **Single features for hit detection:**
    {len(sig)} genes (of {len(sig)+len(no_sig)}) have at least one feature with an absolute value of more than {sig_slider.value} deviations from the center; if in interactive mode, you can change this value with slider below. There are {gene_df.shape[1]} features overall; 400-1000 is "typical", values outside this range might indicate some profiling settings might want to be adjusted.

    The list of genes with at least one significant feature:
    {', '.join(sorted(sig))}

    The list of genes with no significant features:
    {', '.join(sorted(no_sig))}
    """)


@app.cell
def _(interactive, mo, sig_slider):
    if interactive:
        sig_slider_to_show = sig_slider
    else:
        sig_slider_to_show = mo.md("")
    sig_slider_to_show


@app.cell
def _(exp, mo, os, plate, public_root):
    mAP_plot_path = os.path.join(public_root,f"data_exploration_{plate}_{exp}_guide_normalized_all_feature_selected_mAP_activity_scatterplot.png")
    if os.path.exists(mAP_plot_path):
        mo.vstack([
            mo.md("### mAP Activity Plot"),
            mo.image(mAP_plot_path, width = 600)
        ]
        )


@app.cell
def _(exp, interactive, mo, os, pd, plate, public_root):
    mAP_df_path = os.path.join(public_root,f"data_exploration_{plate}_{exp}_guide_normalized_all_feature_selected_mAP_activity.csv.gz")
    if os.path.exists(mAP_df_path):
        mAP_df = pd.read_csv(mAP_df_path)
        if interactive:
            mAP_to_show = mo.vstack([
                mo.md("### mAP Activity Dataframe"),
                mAP_df
            ]
            )
        else:
            mAP_to_show = mo.md("")
    else:
        mAP_to_show = mo.md("")
        mAP_df = pd.DataFrame({})

    mAP_to_show
    return (mAP_df,)


@app.cell
def _(exp, mo, os, plate, public_root):
    mo.vstack([
        mo.md("### Heatmap - per gene"),
        mo.image(os.path.join(public_root,f"data_exploration_{plate}_{exp}_gene_normalized_all_heatmap.png"))
    ]
    )


@app.cell
def _(exp, mo, os, plate, public_root):
    mo.vstack([
        mo.md("### Heatmap - per guide"),
        mo.image(os.path.join(public_root,f"data_exploration_{plate}_{exp}_guide_normalized_all_heatmap.png"))
    ]
    )


@app.cell
def _(exp, interactive, mo, os, pd, plate, public_root):
    gene_df = pd.read_csv(os.path.join(public_root,f"profiles_{plate}_{exp}_gene_normalized_feature_selected_byall.csv.gz"))
    if interactive:
        gene_df_to_show = mo.vstack([
            mo.md("### Per-Gene Profile Dataframe - explore!"),
            gene_df
        ]
        )
    else:
        gene_df_to_show = mo.md("")

    gene_df_to_show
    return (gene_df,)


@app.cell
def _(exp, interactive, mo, os, pd, plate, public_root):
    if interactive:
        guide_df = pd.read_csv(os.path.join(public_root,f"profiles_{plate}_{exp}_guide_normalized_feature_selected_byall.csv.gz"))
        guide_df_to_show = mo.vstack([
            mo.md("### Per-Guide Profile Dataframe - explore!"),
            guide_df
        ]
        )
    else:
        guide_df_to_show = mo.md("")
    guide_df_to_show


@app.cell
def _(exp, glob, os, plate, public_root):
    gene_radar_plot_list = sorted(glob.glob(f"{public_root}/*gene_radar_plots_{exp}_{plate}_*.png",recursive=True))
    gene_radar_plot_dict = {os.path.split(x)[1].split('_')[-2]:x for x in gene_radar_plot_list}
    gene_radar_plot_selectors = sorted(list(gene_radar_plot_dict.keys()))
    return gene_radar_plot_dict, gene_radar_plot_selectors


@app.cell
def _(gene_radar_plot_selectors, interactive, mo):
    if interactive:
        gene_radar_plot_el = mo.ui.dropdown(options=gene_radar_plot_selectors, value = gene_radar_plot_selectors[0], label = 'Choose a gene-level radar plot to view')
        gene_radar_plot_sel = mo.vstack([
            mo.md("### Per-Gene Radar Plots - pick a gene and see what has changed!"),
            gene_radar_plot_el
        ]
        )
    else:
        gene_radar_plot_sel = mo.md("")
    gene_radar_plot_sel
    return (gene_radar_plot_el,)


@app.cell
def _(
    gene_radar_plot_dict,
    gene_radar_plot_el,
    gene_radar_plot_selectors,
    interactive,
    mo,
):
    if interactive:
        gene_radar_plot_to_show = mo.image(gene_radar_plot_dict[gene_radar_plot_el.value])
    else:
        gene_radar_stack = []
        for gene in gene_radar_plot_selectors:
            gene_radar_stack.append(mo.md(f"**{gene}**"))
            gene_radar_stack.append(mo.image(gene_radar_plot_dict[gene]))
        gene_radar_plot_to_show = mo.accordion({"Per-Gene Radar Plots (collapsible for length)":mo.vstack(gene_radar_stack)})
    gene_radar_plot_to_show


@app.cell
def _():
    return


@app.cell
def _(exp, glob, os, plate, public_root):
    sc_plot_list = sorted(glob.glob(f"{public_root}/*single_cell_figures_{exp}*_representative_{plate}.png",recursive=True))
    sc_plot_dict = {os.path.split(x)[1].split(exp)[1].split('_')[1]:x for x in sc_plot_list}
    sc_plot_selectors = list(sc_plot_dict.keys())
    return sc_plot_dict, sc_plot_selectors


@app.cell
def _(interactive, mo, sc_plot_selectors):
    if interactive:
        sc_plot_el = mo.ui.dropdown(options=sc_plot_selectors, value = sc_plot_selectors[0], label = 'Choose a gene-level representative cell image to view')
        sc_plot_sel = mo.vstack([
            mo.md("### Per-Gene Representative cell images - pick a gene and see what has changed!"),
            sc_plot_el
        ]
        )
    else:
        sc_plot_sel = mo.md("")
    sc_plot_sel
    return (sc_plot_el,)


@app.cell
def _(interactive, mo, sc_plot_dict, sc_plot_el, sc_plot_selectors):
    if interactive:
        sc_plot_to_show = mo.image(sc_plot_dict[sc_plot_el.value])
    else:
        sc_plot_stack = []
        for sc in sc_plot_selectors:
            sc_plot_stack.append(mo.md(f"**{sc}**"))
            sc_plot_stack.append(mo.image(sc_plot_dict[sc]))
        sc_plot_to_show = mo.accordion({"Per-Gene Representative cell images (collapsible for length)":mo.vstack(sc_plot_stack)})

    sc_plot_to_show


@app.cell
def _(exp, glob, os, plate, public_root):
    guide_radar_plot_list = sorted(glob.glob(f"{public_root}/*guide_radar_plots_{exp}_{plate}_*.png",recursive=True))
    guide_radar_plot_dict = {'_'.join(os.path.split(x)[1].split('_')[-3:-1]):x for x in guide_radar_plot_list}
    guide_radar_plot_selectors = sorted(list(guide_radar_plot_dict.keys()))
    return guide_radar_plot_dict, guide_radar_plot_selectors


@app.cell
def _(guide_radar_plot_selectors, interactive, mo):
    if interactive:
        guide_radar_plot_el = mo.ui.dropdown(options=guide_radar_plot_selectors, value = guide_radar_plot_selectors[0], label = 'Choose a guide-level radar plot to view')
        guide_radar_plot_sel = mo.vstack([
            mo.md("### Per-Guide Radar Plots - pick a guide and see what has changed!"),
            guide_radar_plot_el
        ]
        )
    else:
        guide_radar_plot_sel = mo.md("")
    guide_radar_plot_sel
    return (guide_radar_plot_el,)


@app.cell
def _(
    guide_radar_plot_dict,
    guide_radar_plot_el,
    guide_radar_plot_selectors,
    interactive,
    mo,
):
    if interactive:
        guide_radar_plot_to_show = mo.image(guide_radar_plot_dict[guide_radar_plot_el.value])
    else:
        guide_radar_plot_to_show = mo.md("")
    guide_radar_plot_to_show


@app.cell
def _(mo):
    mo.md("""
    ## Selected measurements of barcode quality calling
    ### Raw stats for this sub-experiment
    """)


@app.cell
def _(exp, json, read_public_file):
    data_stats = json.loads(read_public_file(f"summary_data_Data_Stats_{exp}.json"))
    data_stats


@app.cell
def _(mo, os, public_root):
    mo.vstack([
        mo.md("### Spot quality bar graph"),
        mo.image(os.path.join(public_root,f"summary_figures_Quality_Spots_by_data_split.png"))
    ]
    )


@app.cell
def _(mo, os, public_root):
    mo.vstack([
        mo.md("### Cell quality bar graph"),
        mo.image(os.path.join(public_root,f"summary_figures_Quality_Cells_by_data_split.png"))
    ]
    )


@app.cell
def _(image_list, mo, plate):
    bias_pics = [x for x in image_list if f'{plate}_observed_minus_exp' in x]
    if len(bias_pics) > 0:
        bias_content = mo.image(bias_pics[0], width = 500)
    else:
        bias_content = mo.md(f"Could not find any files matching `*{plate}_observed_minus_exp*`.")
    mo.vstack([
        mo.md("### Bias in barcoding errors - across all experiments"),
        bias_content
    ]
    )


@app.cell
def _(mo):
    mo.md("""
    ## Selected measurements of overall experiment quality
    """)


@app.cell
def _(batch, glob, mo, os, plate, public_root):
    pheno_illum_pattern = f"*_illumination_painting_{plate}_painting.{batch}_{plate}.montage.png"
    pheno_illum_pics = glob.glob(os.path.join(public_root, pheno_illum_pattern))
    if len(pheno_illum_pics) > 0:
        pheno_illum_content = mo.image(pheno_illum_pics[0])
    else:
        pheno_illum_content = mo.md(f"Could not find any files matching `{pheno_illum_pattern}`.")
    mo.vstack([
        mo.md("### Phenotyping illum corr (not experiment specific)"),
        pheno_illum_content
    ]
    )


@app.cell
def _(batch, glob, mo, os, plate, public_root):
    bc_illum_pattern = f"*_illumination_barcoding_{plate}_barcoding.{batch}_{plate}.montage.png"
    bc_illum_pics = glob.glob(os.path.join(public_root, bc_illum_pattern))
    if len(bc_illum_pics) > 0:
        bc_illum_content = mo.image(bc_illum_pics[0],width=500)
    else:
        bc_illum_content = mo.md(f"Could not find any files matching `{bc_illum_pattern}`.")
    mo.vstack([
        mo.md("### Barcoding illum corr (not experiment specific)"),
        bc_illum_content
    ]
    )


@app.cell
def _(interactive, mo, well_list):
    if interactive:
        barcode_alignment_plot_el = mo.ui.dropdown(options=well_list, value = well_list[0], label = 'Choose a well whose alignment you want to view')
        bc_al_to_show = mo.vstack([
            mo.md("### Barcoding alignment plots - Cycles 2-12 to 1"),
            barcode_alignment_plot_el
        ]
        )
    else:
        bc_al_to_show=mo.md("")
    bc_al_to_show
    return (barcode_alignment_plot_el,)


@app.cell
def _(math, mo, textwrap):
    def make_image_grid(list_of_images,size=400,textwidth=50,columns=False,max_columns = False):
        if not columns:
            columns = round(len(list_of_images)**0.5)
        if max_columns:
            columns = min(columns, max_columns)
        rows = math.ceil(len(list_of_images)/columns)
        grid_image_dict = {x:mo.vstack([mo.md(f"""**{'\n'.join(textwrap.wrap(list_of_images[x],width=textwidth))}**"""),
                                        mo.image(list_of_images[x],width=size)]) for x in range(len(list_of_images))}
        grid_row_list = []
        for row in range(rows):
            grid_col_list = []
            for col in range(columns):
                if (row*columns+col) in grid_image_dict.keys():
                    grid_col_list.append(grid_image_dict[row*columns+col])
            grid_row_list.append(mo.hstack(grid_col_list))
        return mo.vstack(grid_row_list)


    return (make_image_grid,)


@app.cell
def _(
    barcode_alignment_plot_el,
    glob,
    interactive,
    make_image_grid,
    mo,
    plate,
    public_root,
):
    if interactive:
        barcode_alignment_plot_list = sorted(glob.glob(f"{public_root}**/*_alignment_barcoding_{plate}*{barcode_alignment_plot_el.value}_*.png",recursive=True))
        barcode_alignment_plot_list.sort()
        bc_al_plots = make_image_grid(barcode_alignment_plot_list,size=300,textwidth=30, columns=4)
    else:
        bc_al_plots = mo.md("")
    bc_al_plots
    #mo.image(guide_radar_plot_dict[guide_radar_plot_el.value])


@app.cell
def _(glob, make_image_grid, mo, os, plate, public_root, well_list):
    cross_arm = glob.glob(os.path.join(public_root,f"*_alignment_combined_{plate}_{plate}-*_AlignCombined_QC.png"))
    cross_arm_in_exp = [x for x in cross_arm if any(well in x for well in well_list)]
    if len(cross_arm_in_exp) > 0:
        cross_arm_content = make_image_grid(cross_arm_in_exp,size=300,textwidth=30,columns=4)
    else:
        cross_arm_content = mo.md("Cross-arm alignment plots were not generated. Likely because alignment was not performed in the analysis step.")
    mo.vstack([mo.md("### Cross-arm alignment plots"), cross_arm_content])


@app.cell
def _(exp, image_list, mo):
    cell_count_pics = [x for x in image_list if f'summary_figures_plate_layout_cells_count_{exp}' in x]
    if len(cell_count_pics) > 0:
        count_stack = mo.vstack([
            mo.md("### Cell count per site and well"),
        mo.image(cell_count_pics[0],width=150
                 )
        ]
        )
    else:
        count_stack = mo.md("")
    count_stack
    return (cell_count_pics,)


@app.cell
def _(exp, image_list, mo):
    cell_conf_pics = [x for x in image_list if f'summary_figures_plate_layout_percent_confluent_{exp}' in x]
    if len(cell_conf_pics) > 0:
        conf_stack = mo.vstack([
            mo.md("### Over-confluency detection per site and well"),
        mo.image(cell_conf_pics[0],width=150
                 )
        ]
        )
    else:
        conf_stack = mo.vstack([
            mo.md("### Over-confluency detection per site and well"),
            mo.md("No sites flagged as overly confluent.")
        ])

    conf_stack


@app.cell
def _(cell_count_pics, exp, image_list, mo):
    cell_spotless_pics = [x for x in image_list if f'summary_figures_plate_layout_PercentEmpty_{exp}.png' in x]
    if len(cell_spotless_pics) > 0:
        spotless_stack = mo.vstack([
            mo.md("### Percent of cells with no spots per site and well"),
        mo.image(cell_spotless_pics[0],width=150
                 )
        ]
        )
    else:
        spotless_stack = mo.md("")
    spotless_stack


@app.cell
def _(glob, interactive, mo, public_root):
    image_list = glob.glob(f"{public_root}/**/*.png",recursive=True)

    if interactive:
        generic_image_picker = mo.ui.dropdown(options=image_list, value = image_list[0], label = "Pick an image to view")
        gen_image_explorer = mo.vstack([
            mo.md(f"## Want to exlore more? Choose any image generated across all experiments ({len(image_list)} in total)"),
            generic_image_picker
        ]
        )
    else:
        gen_image_explorer = mo.md("")
    gen_image_explorer
    return generic_image_picker, image_list


@app.cell
def _(generic_image_picker, interactive, mo):
    if interactive:
        generic_im = mo.image(generic_image_picker.value, width=400)
    else:
        generic_im = mo.md("")
    generic_im


if __name__ == "__main__":
    app.run()
