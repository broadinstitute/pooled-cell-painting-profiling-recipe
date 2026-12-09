import os
import shutil
import logging
import traceback
import glob
import sys
import json
import subprocess

recipe_path = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(os.path.join(recipe_path, "utils"))
from io_utils import load_configs


def handle_excepthook(exc_type, exc_value, exc_traceback):
    logging.error("Uncaught exception", exc_info=(exc_type, exc_value, exc_traceback))
    traceback_details = "\n".join(traceback.extract_tb(exc_traceback).format())
    print(f"Uncaught Exception: {traceback_details}")


sys.excepthook = handle_excepthook


def printandlog(msg, type="info"):
    print(msg)
    if type == "warning":
        logging.warning(msg)
    else:
        logging.info(msg)

def rename_to_public_folder(root,filename,marimo_folder_loc):
    if 'marimo' not in filename:
        name_without_root = filename[len(root):]
        if name_without_root[0] == '/':
            name_without_root = name_without_root[1:]
        name_without_root = name_without_root.replace('/','_')
        shutil.copy(filename,os.path.join(marimo_folder_loc,name_without_root))

def prep_marimo(path_to_defaults_config, path_to_experiment_config):
    print("Starting 8.prep-marimo")
    defaults_config, experiment_config = load_configs(
        path_to_defaults_config, path_to_experiment_config
    )

    # define experiment variables
    data_sets = experiment_config["data_sets"]

    # define variables
    out_root = defaults_config["directory_structure"]["root"]
    qc_location = experiment_config["qc_report_loc"]

    # Configure logging
    logfolder = os.path.join(out_root, "logs")
    if not os.path.isdir(logfolder):
        os.mkdir(logfolder)
    logging.basicConfig(
        filename=os.path.join(logfolder, "8.prep-marimo.log"),
        level=logging.INFO,
    )

    qc_root = os.path.join(out_root, 'QC')
    marimo_root = os.path.join(qc_root, 'marimo')
    marimo_folder_loc = os.path.join(marimo_root, 'public')

    if not os.path.exists(marimo_folder_loc):
        os.makedirs(marimo_folder_loc,exist_ok=True)

    plate_list = list(set([z for x in data_sets.keys() for y in data_sets[x].keys() for z in data_sets[x][y].keys()]))

    image_recipe_glob = glob.glob(f"{out_root}/**/*.png",recursive=True)
    image_qcfile_glob = glob.glob(f"{qc_location}/**/*.png",recursive=True)
    #all other files should be only for this experiment, but QC files may not be
    image_qcfile_glob_subset = []
    for plate in plate_list:
        image_qcfile_glob_subset += [x for x in image_qcfile_glob if plate in x]
    profiles_glob = glob.glob(f"{out_root}/**/*_normalized_feature_selected_byall.csv.gz",recursive=True)
    mAP_glob = glob.glob(f"{out_root}/**/*_feature_selected_mAP_activity.csv.gz",recursive=True)
    stats_glob = glob.glob(f"{out_root}/**/Data_Stats*.json",recursive=True)

    all_recipe_globs = image_recipe_glob + profiles_glob + mAP_glob + stats_glob
    # don't re-collect files already copied into (or produced under) the QC folder
    all_recipe_globs = [
        x for x in all_recipe_globs if not os.path.abspath(x).startswith(os.path.abspath(qc_root) + os.sep)
    ]
    for each_glob in all_recipe_globs:
        rename_to_public_folder(out_root, each_glob, marimo_folder_loc)
    for each_glob in image_qcfile_glob_subset:
        rename_to_public_folder(qc_location, each_glob, marimo_folder_loc)


    with open(os.path.join(marimo_folder_loc,'data_sets.json'),'w') as f:
        json.dump(data_sets,f)

    with open(os.path.join(marimo_folder_loc,'control_genes.json'),'w') as f:
        json.dump(list(experiment_config["control_genes"]),f)

    shutil.copy(os.path.join(recipe_path, 'scripts','8.1.make_qc_report.py'), os.path.join(marimo_root,'8.1.make_qc_report.py'))

    for data_set in data_sets:
        cmd = ["pixi", "exec", "marimo", "export", "html", os.path.join(marimo_root,'8.1.make_qc_report.py'),
               "--no-include-code", "-o", os.path.join(qc_root, f"QC_Report_Dataset_{data_set}.html"),
               "--sandbox=pixi", "--", "--experiment", data_set, "--interactive", "False"]

        p = subprocess.Popen(
                    cmd,
                )
        p.communicate()

    shutil.rmtree(os.path.join(marimo_root,'__marimo__'))



#################################
# MAIN USER INTERACTION
#################################

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Pass paths to defaults config and experiment config.")
        sys.exit()
    path_to_defaults_config = sys.argv[1]
    path_to_experiment_config = sys.argv[2]
    prep_marimo(path_to_defaults_config, path_to_experiment_config)