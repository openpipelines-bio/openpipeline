workflow run_wf {
  take:
    input_ch

  main:

    output_ch = input_ch
        // Set aside the output for this workflow to avoid conflicts
        | map {id, state -> 
        def new_state = state + ["workflow_output": state.output, "workflow_output_model": state.output_model]
        [id, new_state]
        }
        // Make sure parameters are filled out correctly
        | map { id, state->
          if (!workflow.stubRun) {
            // Check that either a reference dataset or model is provided
            if (!state.reference && !state.reference_model) {
              error("At least one of --reference or --reference_model must be provided.")
            }
            if (state.reference && state.reference_model) {
              log.warn(
                "Both --reference_model and --reference were provided. " +
                "The pre-trained scANVI --reference_model will be used for annotation, the --reference dataset will be ignored."
              )
            }
            // Make sure all required parameters are provided if a reference dataset is to be used
            if (state.reference && !state.reference_model && !state.reference_obs_target) {
              error("--reference_obs_target must be provided if --reference is used for scANVI model training.")
            }
            if (state.reference && !state.reference_model && !state.reference_obs_batch_label) {
              error("--reference_obs_batch_label must be provided if --reference is used for scANVI model training.")
            }
          }
          [id, state]
        }

        // Generate scanvi model from the reference data
        | scanvi_model.run(
          runIf: { id, state -> 
            !state.reference_model 
          },
          fromState: [
              "input": "reference",
              "modality": "modality",
              "layer": "layer",
              "obs_target": "reference_obs_target",
              "obs_batch_label": "reference_obs_batch_label",
              "obs_size_factor": "reference_obs_size_factor",
              "obs_categorical_covariate": "reference_obs_categorical_covariate",
              "obs_continuous_covariate": "reference_obs_continuous_covariate",
              "unlabeled_category": "unlabeled_category",
              "var_hvg": "reference_var_hvg",
              "var_gene_names": "reference_var_gene_names",
              "early_stopping": "early_stopping",
              "early_stopping_monitor": "early_stopping_monitor",
              "early_stopping_patience": "early_stopping_patience",
              "early_stopping_min_delta": "early_stopping_min_delta",
              "max_epochs": "max_epochs",
              "reduce_lr_on_plateau": "reduce_lr_on_plateau",
              "lr_factor": "lr_factor",
              "lr_patience": "lr_patience",
              "sanitize_ensembl_ids": "sanitize_ensembl_ids",
              // "output_obsm_integrated_scanvi": "output_obsm_integrated"
          ],
          args: [
              "output_obsm_integrated_scanvi": "X_integrated_scanvi"
          ],
          toState: [
              "reference": "output",
              "reference_model": "output_scanvi_model"
          ]
        )

        // Update scANVI reference model with query data and integrate+annotate query data
        | scarches.run(
          fromState: [
              "input": "input",
              "layer": "layer",
              "modality": "modality",
              "input_obs_batch": "input_obs_batch_label",
              "input_var_gene_names": "input_var_gene_names",
              "input_obs_size_factor": "input_obs_size_factor",
              "input_obs_categorical_covariate": "input_obs_categorical_covariate",
              "input_obs_continuous_covariate": "input_obs_continuous_covariate",
              "reference": "reference_model",
              "obsm_output": "output_obsm_integrated",
              "obs_output_predictions": "output_obs_predictions",
              "obs_output_probabilities": "output_obs_probabilities",
              "early_stopping": "early_stopping",
              "early_stopping_monitor": "early_stopping_monitor",
              "early_stopping_patience": "early_stopping_patience",
              "early_stopping_min_delta": "early_stopping_min_delta",
              "max_epochs": "max_epochs",
              "reduce_lr_on_plateau": "reduce_lr_on_plateau",
              "lr_factor": "lr_factor",
              "lr_patience": "lr_patience",
              "output": "workflow_output",
              "model_output": "workflow_output_model",
              "sanitize_ensembl_ids": "sanitize_ensembl_ids"
          ],
          toState: [
              "input": "output",
              "output_model": "model_output"
          ]
        )
        | view {"After scarches: $it"}
        // Perform neighbors calculation, leiden clustering and umap dimred on the integrated query data
        | neighbors_leiden_umap.run(
          fromState: [
              "input": "input",
              "modality": "modality",
              "obsm_input": "output_obsm_integrated",
              "output": "workflow_output",
              "leiden_resolution": "leiden_resolution",
              "device_type": "device_type",
              "managed_memory": "managed_memory"
          ],
          args: [
              "uns_neighbors": "scanvi_integration_neighbors",
              "obsp_neighbor_distances": "scanvi_integration_distances",
              "obsp_neighbor_connectivities": "scanvi_integration_connectivities",
              "obs_cluster": "scanvi_integration_leiden",
              "obsm_umap": "X_scanvi_umap"
          ],
          toState: [ "output": "output" ]
        )
        | setState(["output", "output_model"])

  emit:
    output_ch
}
