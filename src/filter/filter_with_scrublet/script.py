import scrublet as scr
import mudata as mu
import numpy as np
import sys
import pandas as pd

### VIASH START
par = {
    "input": "resources_test/pbmc_1k_protein_v3/pbmc_1k_protein_v3_filtered_feature_bc_matrix.h5mu",
    # "input": "output/pbmc_1k_protein_v3_filtered_feature_bc_matrix.h5mu.h5mu",
    "modality": "rna",
    "output": "output.h5mu",
    "output_compression": "gzip",
    "obs_name_filter": "filter_with_scrublet",
    "expected_doublet_rate": 0.05,
    "min_counts": 2,
    "min_cells": 3,
    "min_gene_variablity_percent": 85,
    "num_pca_components": 30,
    "distance_metric": "euclidean",
    "obs_name_doublet_score": "scrublet_doublet_score",
    "obs_name_predicted_doublets": "scrublet_predicted_doublets",
    "do_subset": True,
    "layer": None,
    "stdev_doublet_rate": None,
    "sim_doublet_ratio": None,
    "n_neighbors": None,
    "scrublet_score_threshold": None,
}
meta = {
    "name": "scrublet",
    "resources_dir": "src/utils",
}
### VIASH END

sys.path.append(meta["resources_dir"])
from setup_logger import setup_logger
from compress_h5mu import write_h5ad_to_h5mu_with_compression


logger = setup_logger()

logger.info("Component '%s' started.", meta["name"])
logger.info("Reading %s, modality %s", par["input"], par["modality"])
data = mu.read_h5ad(par["input"], mod=par["modality"])
logger.info("Read modality '%s': %s", par["modality"], data)

logger.info("Using layer '%s'.", "X" if not par["layer"] else par["layer"])
input_layer = data.X if not par["layer"] else data.layers[par["layer"]]

if 0 in input_layer.shape:
    raise ValueError(
        f"Modality {par['modality']} of input Mudata {par['input']} appears "
        f"to be empty (shape: {input_layer.shape})."
    )

logger.info("\tRunning scrublet")
initializer_args = {
    arg: par[arg]
    for arg in (
        "expected_doublet_rate",
        "stdev_doublet_rate",
        "n_neighbors",
        "sim_doublet_ratio",
    )
    if par[arg] is not None
}
logger.info(
    "\tScrublet arguments: %s, min_counts=%s, min_cells=%s, "
    "min_gene_variability_pctl=%s, n_prin_comps=%s, distance_metric=%s",
    ", ".join(f"{arg}={value}" for arg, value in initializer_args.items()),
    par["min_counts"],
    par["min_cells"],
    par["min_gene_variablity_percent"],
    par["num_pca_components"],
    par["distance_metric"],
)
scrub = scr.Scrublet(input_layer, **initializer_args)

doublet_scores, predicted_doublets = scrub.scrub_doublets(
    min_counts=par["min_counts"],
    min_cells=par["min_cells"],
    min_gene_variability_pctl=par["min_gene_variablity_percent"],
    n_prin_comps=par["num_pca_components"],
    distance_metric=par["distance_metric"],
    use_approx_neighbors=False,
)
logger.info("Done running scrublet.")
if par["scrublet_score_threshold"] is not None:
    logger.info(
        "\tApplying manual doublet score threshold of %s",
        par["scrublet_score_threshold"],
    )
    predicted_doublets = scrub.call_doublets(threshold=par["scrublet_score_threshold"])

try:
    keep_cells = np.invert(predicted_doublets)
except TypeError:
    # Scrublet might not throw an error and return None if it fails to detect doublets...
    if par["scrublet_score_threshold"]:
        raise RuntimeError(
            "Scrublet could not detect doublets even with a manual threshold set."
        )
    if not par["allow_automatic_threshold_detection_fail"]:
        raise RuntimeError(
            "Scrublet could not automatically detect the doublet score threshold. "
            "Either --allow_automatic_threshold_detection_fail can be used to ignore this failure "
            "and set the corresponding output columns to NA, or a manual --scrublet_score_threshold can be provided."
        )
    logger.info(
        "\tScrublet could not automatically detect the doublet score threshold. Setting output columns to NA."
    )
    keep_cells = np.nan
    doublet_scores = np.nan
else:
    logger.info(
        "Scrublet predicted %d out of %d cells to be doublets, "
        "using a doublet score threshold of %s.",
        predicted_doublets.sum(),
        data.n_obs,
        scrub.threshold_,
    )


logger.info("\tStoring output into .obs")
if par["obs_name_doublet_score"] is not None:
    logger.info("Storing doublet scores in .obs['%s'].", par["obs_name_doublet_score"])
    data.obs[par["obs_name_doublet_score"]] = doublet_scores
    data.obs[par["obs_name_doublet_score"]] = data.obs[
        par["obs_name_doublet_score"]
    ].astype("float64")
if par["obs_name_filter"] is not None:
    logger.info("Storing cell filter in .obs['%s'].", par["obs_name_filter"])
    data.obs[par["obs_name_filter"]] = keep_cells
    data.obs[par["obs_name_filter"]] = data.obs[par["obs_name_filter"]].astype(
        pd.BooleanDtype()
    )

if par["do_subset"]:
    if pd.api.types.is_scalar(keep_cells) and pd.isna(keep_cells):
        logger.warning("Not subsetting beacuse doublets were not predicted")
    else:
        logger.info("Removing predicted doublets from the data.")
        data = data[keep_cells, :]
        logger.info("Filtered data: %s", data)
else:
    logger.info("Not subsetting the data because 'do_subset' is not set.")

logger.info(
    "Writing h5mu to %s, with compression %s", par["output"], par["output_compression"]
)
write_h5ad_to_h5mu_with_compression(
    par["output"], par["input"], par["modality"], data, par["output_compression"]
)
logger.info("Finished")
