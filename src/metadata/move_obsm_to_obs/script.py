import sys
from functools import partial
from mudata import read_h5ad

## VIASH START
par = {
    "input": "input.h5mu",
    "modality": "mod1",
    "obsm_key": "obsm_key",
    "output": "output.h5mu",
    "output_compression": "gzip",
}
## VIASH END

sys.path.append(meta["resources_dir"])
from setup_logger import setup_logger
from compress_h5mu import write_h5ad_to_h5mu_with_compression

logger = setup_logger()

logger.info("Component '%s' started.", meta["name"])
logger.info("Reading modality %s from file %s", par["modality"], par["input"])
try:
    mod_data = read_h5ad(par["input"], mod=par["modality"])
except KeyError:
    raise ValueError(f"Modality {par['modality']} does not exist.")

logger.info("Read modality '%s': %s", par["modality"], mod_data)

logger.info("Moving .obsm key %s", par["obsm_key"])
try:
    obsm_matrix = mod_data.obsm[par["obsm_key"]].copy()
except KeyError:
    raise ValueError(
        f".obsm key {par['obsm_key']} was not found in "
        f".obsm slot for modality {par['modality']}."
    )


obsm_matrix.rename(
    partial("{key}_{}".format, key=par["obsm_key"]),
    axis="columns",
    copy=False,
    inplace=True,
)

logger.info(
    "Adding the following columns to .obs: '%s'.",
    "', '".join(map(str, obsm_matrix.columns)),
)
overwritten_columns = mod_data.obs.columns.intersection(obsm_matrix.columns)
if not overwritten_columns.empty:
    logger.info(
        "Overwriting existing .obs columns: '%s'.",
        "', '".join(map(str, overwritten_columns)),
    )
logger.info(f".obs names: {mod_data.obs_names}")
logger.info(f".obsm index: {obsm_matrix.index}")
new_obs = mod_data.obs.drop(obsm_matrix.columns, axis=1, errors="ignore")
new_obs = new_obs.merge(
    obsm_matrix,
    how="left",
    left_index=True,
    right_index=True,
)
mod_data.obs = new_obs
logger.info("Removing key '%s' from .obsm.", par["obsm_key"])
del mod_data.obsm[par["obsm_key"]]

logger.info(
    "Write output to %s with compression %s", par["output"], par["output_compression"]
)
write_h5ad_to_h5mu_with_compression(
    par["output"], par["input"], par["modality"], mod_data, par["output_compression"]
)
logger.info("Finished")
