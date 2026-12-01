workflow run_wf {
  take:
  input_ch

  main:
  output_ch = input_ch
    | map {id, state -> 
      def new_state = state + ["workflow_output": state.output]
      [id, new_state]
    }
    | pca_cpu_or_gpu.run(
      fromState: [
        "input": "input", 
        "obsm_output": "obsm_pca",
        "var_input": "var_pca_feature_selection",
        "modality": "modality",
        "overwrite": "pca_overwrite",
        "layer": "layer",
        "varm_output": "pca_loadings_varm_output",
        "uns_output": "pca_variance_uns_output",
        "device_type": "device_type",
        "managed_memory": "managed_memory",
      ],
      toState: ["input": "output"]
    )
    | neighbors_leiden_umap.run(
      fromState: [
        "input": "input",
        "obsm_input": "obsm_pca",
        "modality": "modality",
        "uns_neighbors": "uns_neighbors",
        "obsp_neighbor_distances": "obsp_neighbor_distances",
        "obsp_neighbor_connectivities": "obsp_neighbor_connectivities",
        "output": "workflow_output",
        "obsm_umap": "obsm_umap",
        "device_type": "device_type",
        "managed_memory": "managed_memory",
      ],
      toState: ["output": "output"],
      args: [
        "leiden_resolution": [] // disable leiden
      ]
    )
    | setState(["output"])

  emit:
  output_ch
}