from __future__ import annotations
import sys
import anndata
import mudata as mu
import pandas as pd
import numpy as np
from collections.abc import Iterable
from multiprocessing import Pool
from pathlib import Path
from h5py import File as H5File
from typing import Literal
import shutil

### VIASH START
par = {
    "input": [
        "resources_test/concat_test_data/e18_mouse_brain_fresh_5k_filtered_feature_bc_matrix_subset_unique_obs.h5mu",
        "resources_test/concat_test_data/human_brain_3k_filtered_feature_bc_matrix_subset_unique_obs.h5mu",
    ],
    "output": "foo.h5mu",
    "input_id": ["mouse", "human"],
    "obsp_keys": [],
    "other_axis_mode": "move",
    "output_compression": "gzip",
    "uns_merge_mode": "make_unique",
}
meta = {"cpus": 10, "resources_dir": "resources_test/"}
### VIASH END

sys.path.append(meta["resources_dir"])
from compress_h5mu import compress_h5mu
from setup_logger import setup_logger

logger = setup_logger()


def nunique(row):
    unique = pd.unique(row)
    unique_without_na = pd.core.dtypes.missing.remove_na_arraylike(unique)
    return len(unique_without_na) > 1


def any_row_contains_duplicate_values(n_processes: int, frame: pd.DataFrame) -> bool:
    """
    Check if any row contains duplicate values, that are not NA.
    """
    numpy_array = frame.to_numpy()
    with Pool(n_processes) as pool:
        is_duplicated = pool.map(nunique, iter(numpy_array))
    return any(is_duplicated)


def concatenate_matrices(
    n_processes: int, matrices: dict[str, pd.DataFrame], align_to: pd.Index
) -> tuple[
    dict[str, pd.DataFrame], pd.DataFrame | None, dict[str, pd.core.dtypes.dtypes.Dtype]
]:
    """
    Merge matrices by combining columns that have the same name.
    Columns that contain conflicting values (e.i. the columns have different values),
    are not merged, but instead moved to a new dataframe.
    """
    column_names = set(column_name for var in matrices.values() for column_name in var)
    logger.debug("Trying to concatenate columns: %s.", ",".join(column_names))
    if not column_names:
        return {}, pd.DataFrame(index=align_to)
    conflicts, concatenated_matrix = split_conflicts_and_concatenated_columns(
        n_processes, matrices, column_names, align_to
    )
    concatenated_matrix = cast_to_writeable_dtype(concatenated_matrix)
    conflicts = {
        conflict_name: cast_to_writeable_dtype(conflict_df)
        for conflict_name, conflict_df in conflicts.items()
    }
    return conflicts, concatenated_matrix


def get_first_non_na_value_vector(df):
    numpy_arr = df.to_numpy()
    n_rows, n_cols = numpy_arr.shape
    col_index = pd.isna(numpy_arr).argmin(axis=1)
    flat_index = n_cols * np.arange(n_rows) + col_index
    return pd.Series(numpy_arr.ravel()[flat_index], index=df.index, name=df.columns[0])


def make_uns_keys_unique(mod_data, concatenated_data):
    """
    Check if the uns keys across samples are unique before adding them
    to the final concatenated object. If a conflict occurs between the samples,
    add the sample ID to make the key unique again.
    """
    all_uns_keys = {}
    for sample_id, mod in mod_data.items():
        for uns_key, _ in mod.uns.items():
            all_uns_keys.setdefault(uns_key, []).append(sample_id)
    for uns_key, samples_ids in all_uns_keys.items():
        assert samples_ids
        if len(samples_ids) == 1:
            sample_id = samples_ids[0]
            concatenated_data.uns[uns_key] = mod_data[sample_id].uns[uns_key]
        else:
            for sample_id in samples_ids:
                concatenated_data.uns[f"{sample_id}_{uns_key}"] = mod_data[
                    sample_id
                ].uns[uns_key]
    return concatenated_data


def split_conflicts_and_concatenated_columns(
    n_processes: int,
    matrices: dict[str, pd.DataFrame],
    column_names: Iterable[str],
    align_to: pd.Index,
) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    """
    Retrieve columns with the same name from a list of dataframes which are
    identical across all the frames (ignoring NA values).
    Columns which are not the same are regarded as 'conflicts',
    which are stored in seperate dataframes, one per columns
    with the same name that store conflicting values.
    """
    conflicts = {}
    concatenated_matrix = []
    for column_name in column_names:
        columns = {
            input_id: var[column_name]
            for input_id, var in matrices.items()
            if column_name in var
        }
        assert columns, "Some columns should have been found."
        concatenated_columns = pd.concat(
            columns.values(), axis=1, join="outer", sort=False
        )
        if any_row_contains_duplicate_values(n_processes, concatenated_columns):
            concatenated_columns.columns = (
                columns.keys()
            )  # Use the sample id as column name
            concatenated_columns = concatenated_columns.reindex(align_to, copy=False)
            conflicts[f"conflict_{column_name}"] = concatenated_columns
        else:
            unique_values = get_first_non_na_value_vector(concatenated_columns)
            concatenated_matrix.append(unique_values)
    if not concatenated_matrix:
        return conflicts, pd.DataFrame(index=align_to)
    concatenated_matrix = pd.concat(
        concatenated_matrix, join="outer", axis=1, sort=False
    )
    concatenated_matrix = concatenated_matrix.reindex(align_to, copy=False)
    return conflicts, concatenated_matrix


def cast_to_writeable_dtype(result: pd.DataFrame) -> pd.DataFrame:
    """
    Cast the dataframe to dtypes that can be written by mudata.
    """
    # dtype inferral workfs better with np.nan
    result = result.replace({pd.NA: np.nan})

    # MuData supports nullable booleans and ints
    # ie. `IntegerArray` and `BooleanArray`
    result = result.convert_dtypes(
        infer_objects=True,
        convert_integer=True,
        convert_string=False,
        convert_boolean=True,
        convert_floating=False,
    )

    # Convert leftover 'object' columns (strings or mixed types) to the 'str' dtype,
    # which keeps NA values and can be written by anndata
    object_cols = result.columns[result.dtypes == "object"]
    result[object_cols] = result[object_cols].astype("str")
    return result


def split_conflicts_modalities(
    n_processes: int, samples: dict[str, anndata.AnnData], output: anndata.AnnData
) -> anndata.AnnData:
    """
    Merge .var and .obs matrices of the anndata objects. Columns are merged
    when the values (excl NA) are the same in each of the matrices.
    Conflicting columns are moved to a separate dataframe (one dataframe for each column,
    containing all the corresponding column from each sample).
    """
    matrices_to_parse = ("var", "obs")
    for matrix_name in matrices_to_parse:
        matrices = {
            sample_id: getattr(sample, matrix_name)
            for sample_id, sample in samples.items()
        }
        output_index = getattr(output, matrix_name).index
        conflicts, concatenated_matrix = concatenate_matrices(
            n_processes, matrices, output_index
        )
        if concatenated_matrix.empty:
            concatenated_matrix.index = output_index

        # Even though we did not touch the varm and obsm matrices that were already present,
        # the joining of observations might have caused a dtype change in these matrices as well
        # so these also need to be casted to a writable dtype...
        for multidim_name, multidim_data in getattr(output, f"{matrix_name}m").items():
            new_data = (
                cast_to_writeable_dtype(multidim_data)
                if isinstance(multidim_data, pd.DataFrame)
                else multidim_data
            )
            getattr(output, f"{matrix_name}m")[multidim_name] = new_data

        # Write the conflicts to the output
        if conflicts:
            logger.info(
                "Found columns with conflicting values across samples in .%s; "
                "moving them to .%sm: %s",
                matrix_name,
                matrix_name,
                ", ".join(sorted(conflicts)),
            )
        for conflict_name, conflict_data in conflicts.items():
            getattr(output, f"{matrix_name}m")[conflict_name] = conflict_data

        # Set other annotation matrices in the output
        setattr(output, matrix_name, concatenated_matrix)

    return output


def concatenate_modality(
    n_processes: int,
    mod: str | None,
    input_files: Iterable[str | Path],
    other_axis_mode: str,
    uns_merge_mode: str,
    input_ids: tuple[str],
) -> anndata.AnnData:
    concat_modes = {
        "move": "unique",
    }
    other_axis_mode_to_apply = concat_modes.get(other_axis_mode, other_axis_mode)

    uns_merge_modes = {"make_unique": None}
    uns_merge_mode_to_apply = uns_merge_modes.get(uns_merge_mode, uns_merge_mode)

    mod_data = {}
    for input_id, input_file in zip(input_ids, input_files):
        if mod is not None:
            try:
                logger.info(
                    "Reading modality '%s' for sample '%s' from '%s'.",
                    mod,
                    input_id,
                    input_file,
                )
                data = mu.read_h5ad(input_file, mod=mod)
                logger.info(
                    "Read %d observations and %d variables.", data.n_obs, data.n_vars
                )

                # Remove obsp keys that are not in par["obsp_keys"]
                obsp_keys_to_keep = par.get("obsp_keys") or []
                obsp_keys_to_remove = set(data.obsp.keys()) - set(obsp_keys_to_keep)
                if obsp_keys_to_remove:
                    logger.info(
                        "Removing .obsp keys: %s",
                        ", ".join(sorted(map(str, obsp_keys_to_remove))),
                    )
                for key in obsp_keys_to_remove:
                    try:
                        del data.obsp[key]
                    except KeyError:
                        pass

                mod_data[input_id] = data

            except KeyError as e:  # Modality does not exist for this sample, skip it
                if (
                    f"Unable to synchronously open object (object '{mod}' doesn't exist)"
                    not in str(e)
                ):
                    raise e
                logger.info(
                    "Modality '%s' not found for sample '%s', skipping.", mod, input_id
                )
        else:  # When mod=None, process the 'global' h5mu state
            with H5File(input_file, "r") as input_h5:
                if "uns" in input_h5.keys():
                    uns_data = anndata.io.read_elem(input_h5["uns"])
                    if uns_data:
                        mod_data[input_id] = anndata.AnnData(uns=uns_data)

    if not mod_data:
        return anndata.AnnData()

    logger.info(
        "Concatenating %s from %d samples (merge strategy: '%s').",
        f"modality '{mod}'" if mod is not None else "global .uns data",
        len(mod_data),
        other_axis_mode,
    )
    concatenated_data = anndata.concat(
        mod_data.values(),
        join="outer",
        pairwise=True if par["obsp_keys"] else False,
        merge=other_axis_mode_to_apply,
        uns_merge=uns_merge_mode_to_apply,
    )

    if other_axis_mode == "move":
        concatenated_data = split_conflicts_modalities(
            n_processes, mod_data, concatenated_data
        )

    if uns_merge_mode == "make_unique":
        concatenated_data = make_uns_keys_unique(mod_data, concatenated_data)

    if mod is not None:
        logger.info(
            "Concatenated modality '%s' has %d observations and %d variables.",
            mod,
            concatenated_data.n_obs,
            concatenated_data.n_vars,
        )
    return concatenated_data


def get_modality_obs_names(input_file: Path, modalities: Iterable[str]) -> pd.Index:
    """
    Get the observation names of the selected modalities of a sample.
    """
    obs_names = pd.Index([])
    with H5File(input_file, "r") as input_h5:
        for mod in modalities:
            if mod not in input_h5["mod"]:
                continue
            obs_group = input_h5["mod"][mod]["obs"]
            index = anndata.io.read_elem(obs_group[obs_group.attrs["_index"]])
            obs_names = obs_names.union(pd.Index(index))
    return obs_names


def get_global_columns_to_pull(
    input_files: list[Path],
    axis: Literal["obs", "var"],
    modality_columns: dict[str, set[str]],
) -> set[str]:
    """
    Get the names of the modality columns that were pulled into the global
    annotation frame (.obs or .var) of at least one sample.

    A global column matches a modality column by its base name: either 'mod:column'
    (split on the first colon, as mudata adds a single modality prefix) or 'column'.
    Global columns that match no column of the output's modalities (global-only
    columns, or columns pulled from a modality that is not being output) are dropped.
    """
    all_modality_columns = set().union(*modality_columns.values())
    to_pull, dropped = set(), set()
    for input_file in input_files:
        with H5File(input_file, "r") as input_h5:
            column_names = (
                input_h5[axis].attrs.get("column-order", []) if axis in input_h5 else []
            )
        for column_name in column_names:
            if isinstance(column_name, bytes):
                column_name = column_name.decode()
            prefix, sep, base_name = column_name.partition(":")
            if sep and base_name in modality_columns.get(prefix, ()):
                to_pull.add(base_name)
            elif column_name in all_modality_columns:
                to_pull.add(column_name)
            else:
                dropped.add(column_name)
    if dropped:
        logger.warning(
            "Dropping global .%s columns that do not match a column of the output's "
            "modalities: %s",
            axis,
            ", ".join(sorted(dropped)),
        )
    return to_pull


def write_global_annotations(
    output_file: Path, modalities: list[str], input_files: list[Path]
) -> None:
    """
    Fill the global .obs and .var of the output with the modality columns that were
    pulled into the global frames of the samples. The columns are pulled again from
    the concatenated modalities, so they hold the current modality values and use
    the mudata naming ('mod:column', or 'column' for .var columns that are present
    in all modalities).
    """
    # Only the annotation frames are needed to pull the columns
    with H5File(output_file, "r") as output_h5:
        mdata = mu.MuData(
            {
                mod: anndata.AnnData(
                    obs=anndata.io.read_elem(output_h5["mod"][mod]["obs"]),
                    var=anndata.io.read_elem(output_h5["mod"][mod]["var"]),
                )
                for mod in modalities
            }
        )

    with H5File(output_file, "r+") as output_h5:
        for axis in ("obs", "var"):
            modality_frames = {
                mod: getattr(mod_data, axis) for mod, mod_data in mdata.mod.items()
            }
            columns_to_pull = get_global_columns_to_pull(
                input_files,
                axis,
                {mod: set(frame.columns) for mod, frame in modality_frames.items()},
            )
            if not columns_to_pull:
                continue
            logger.info(
                "Pulling global .%s columns: %s",
                axis,
                ", ".join(sorted(columns_to_pull)),
            )
            # mudata fails to pull a column that is categorical in one modality and
            # not in a later one. Categoricals are restored when writing the frame.
            for frame in modality_frames.values():
                for column in frame.columns.intersection(list(columns_to_pull)):
                    if isinstance(frame[column].dtype, pd.CategoricalDtype):
                        frame[column] = frame[column].astype(object).infer_objects()
            getattr(mdata, f"pull_{axis}")(columns=sorted(columns_to_pull))

            # Write the global elements the same way mudata does
            anndata.io.write_elem(
                output_h5,
                axis,
                mdata.strings_to_categoricals(getattr(mdata, axis).copy()),
            )
            for element in (f"{axis}m", f"{axis}map"):
                anndata.io.write_elem(output_h5, element, dict(getattr(mdata, element)))


def concatenate_modalities(
    n_processes: int,
    modalities: list[str],
    input_files: Path | str,
    other_axis_mode: str,
    uns_merge_mode: str,
    output_file: Path | str,
    compression: Literal["gzip"] | Literal["lzf"],
    input_ids: tuple[str] | None = None,
) -> None:
    """
    Join the modalities together into a single multimodal sample.
    """
    logger.info("Concatenating samples.")
    logger.info("Modalities to concatenate: %s.", ", ".join(sorted(modalities)))
    output_file, input_files = (
        Path(output_file),
        [Path(input_file) for input_file in input_files],
    )
    # The same observation can be in different modalities of different samples,
    # which is not detected when checking each modality separately.
    sample_obs_names = [
        get_modality_obs_names(input_file, modalities) for input_file in input_files
    ]
    logger.info("Checking that observations are unique across samples.")
    if not pd.Index([]).append(sample_obs_names).is_unique:
        raise ValueError("Observations are not unique across samples.")

    output_file_uncompressed = output_file.with_name(
        output_file.stem + "_uncompressed.h5mu"
    )
    output_file_uncompressed.touch()
    # Create empty mudata file
    mdata = mu.MuData({modality: anndata.AnnData() for modality in modalities})
    mdata.write(output_file_uncompressed, compression=compression)

    # Use "None" for the global slots (not assigned to any modality)
    for mod_name in modalities + [
        None,
    ]:
        new_mod = concatenate_modality(
            n_processes,
            mod_name,
            input_files,
            other_axis_mode,
            uns_merge_mode,
            input_ids,
        )
        if mod_name is None:
            if new_mod.uns:
                logger.info(
                    "Writing global .uns to '%s'.",
                    output_file_uncompressed,
                )
                with H5File(output_file_uncompressed, "r+") as open_h5mu_file:
                    anndata.io.write_elem(open_h5mu_file, "uns", dict(new_mod.uns))
            continue
        logger.info(
            "Writing out modality '%s' to '%s' with compression '%s'.",
            mod_name,
            output_file_uncompressed,
            compression,
        )
        mu.write_h5ad(output_file_uncompressed, data=new_mod, mod=mod_name)

    logger.info("Writing global .obs and .var annotations.")
    write_global_annotations(output_file_uncompressed, modalities, input_files)

    if compression:
        logger.info(
            "Writing output to '%s' with compression '%s'.", output_file, compression
        )
        compress_h5mu(output_file_uncompressed, output_file, compression=compression)
        output_file_uncompressed.unlink()
    else:
        logger.info("Moving output to '%s' without compression.", output_file)
        shutil.move(output_file_uncompressed, output_file)

    logger.info("Concatenation successful.")


def main() -> None:
    logger.info("Component '%s' started.", meta["name"])
    # Get a list of all possible modalities
    mods = set()
    for path in par["input"]:
        try:
            with H5File(path, "r") as f_root:
                mods = mods | set(f_root["mod"].keys())
        except OSError:
            raise OSError(f"Failed to load {path}. Is it a valid h5 file?")
    logger.info("Found modalities in input files: %s.", ", ".join(sorted(mods)))

    input_ids = None
    if par["input_id"]:
        input_ids: tuple[str] = tuple(i.strip() for i in par["input_id"])
        if len(input_ids) != len(par["input"]):
            raise ValueError(
                "The number of sample names must match the number of sample files."
            )

        if len(set(input_ids)) != len(input_ids):
            raise ValueError("The sample names should be unique.")

    logger.info("\nConcatenating data from paths:\n\t%s", "\n\t".join(par["input"]))

    if par["other_axis_mode"] == "move" and not input_ids:
        raise ValueError("--mode 'move' requires --input_ids.")

    n_processes = meta["cpus"] if meta["cpus"] else 1
    logger.info("Using %d processes.", n_processes)

    if par["modality"]:
        par["modality"] = set(par["modality"])
        if not par["modality"].issubset(mods):
            mods_joined, input_mods_joined = ", ".join(mods), ", ".join(par["modality"])
            raise ValueError(
                f"One of the modalities provided ({input_mods_joined}) is not available in the input data {mods_joined}"
            )
        mods = par["modality"]
        logger.info(
            "Only concatenating selected modalities: %s.", ", ".join(sorted(mods))
        )

    concatenate_modalities(
        n_processes,
        list(mods),
        par["input"],
        par["other_axis_mode"],
        par["uns_merge_mode"],
        par["output"],
        par["output_compression"],
        input_ids=input_ids,
    )
    logger.info("Finished")


if __name__ == "__main__":
    main()
