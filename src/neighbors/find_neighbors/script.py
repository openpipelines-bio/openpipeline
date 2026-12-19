import sys
import mudata as mu
import scanpy as sc

## VIASH START
par = {
    "input": "resources_test/pbmc_1k_protein_v3/pbmc_1k_protein_v3_mms.h5mu",
    "output": "output.h5mu",
    "metric": "cosine",
    "num_neighbors": 15,
    "modality": "rna",
    "obsm_input": "X_pca",
    "uns_output": "neighbors",
    "obsp_distances": "distances",
    "obsp_connectivities": "connectivities",
    "seed": None,
}
meta = {"resources_dir": "."}
## VIASH END

sys.path.append(meta["resources_dir"])
from setup_logger import setup_logger
from compress_h5mu import write_h5ad_to_h5mu_with_compression

logger = setup_logger()

logger.info("Component '%s' started.", meta["name"])
logger.info("Reading input modality %s from %s", par["modality"], par["input"])
adata = mu.read_h5ad(par["input"], mod=par["modality"])
logger.info("Read modality '%s': %s", par["modality"], adata)

logger.info("Computing a neighborhood graph.")
logger.info(
    "Using representation '.obsm[\"%s\"]', %s neighbors, metric '%s' and seed '%s'.",
    par["obsm_input"],
    par["num_neighbors"],
    par["metric"],
    par["seed"],
)
neighbors = sc.Neighbors(adata)
neighbors.compute_neighbors(
    n_neighbors=par["num_neighbors"],
    use_rep=par["obsm_input"],
    metric=par["metric"],
    random_state=par["seed"],
    method="umap",
)
logger.info("Done computing the neighborhood graph.")

logger.info(
    "Storing neighbors metadata in '.uns[\"%s\"]', distances in '.obsp[\"%s\"]' "
    "and connectivities in '.obsp[\"%s\"]'.",
    par["uns_output"],
    par["obsp_distances"],
    par["obsp_connectivities"],
)
adata.uns[par["uns_output"]] = {
    "connectivities_key": par["obsp_connectivities"],
    "distances_key": par["obsp_distances"],
    "params": {
        "n_neighbors": neighbors.n_neighbors,
        "method": "umap",
        "random_state": par["seed"],
        "metric": par["metric"],
        "use_rep": par["obsm_input"],
    },
}

adata.obsp[par["obsp_distances"]] = neighbors.distances
adata.obsp[par["obsp_connectivities"]] = neighbors.connectivities


logger.info(
    "Writing to %s with compression %s", par["output"], par["output_compression"]
)
write_h5ad_to_h5mu_with_compression(
    par["output"], par["input"], par["modality"], adata, par["output_compression"]
)
logger.info("Finished")
