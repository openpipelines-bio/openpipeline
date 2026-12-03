workflow run_wf {
  take:
  input_ch

  main:
  bbknn_ch = input_ch
    // Make sure there is not conflict between the output from this workflow
    // And the output from any of the components
    | map {id, state ->
      def new_state = state + ["workflow_output": state.output]
      [id, new_state]
    }
    // compute bbknn graph
    | bbknn_cpu_or_gpu.run(
      fromState: [
        "input": "input",
        "modality": "modality",
        "obsm_input": "obsm_input",
        "batch_key": "obs_batch",
        "uns_output": "uns_output",
        "obsp_distances": "obsp_distances",
        "obsp_connectivities": "obsp_connectivities",
        "neighbors_within_batch": "n_neighbors_within_batch",
        "n_pcs": "n_pcs",
        "trim": "n_trim",
        "device_type": "device_type",
        "managed_memory": "managed_memory",
      ],
      toState: [
        "input": "output"
      ]
    )
  with_leiden_ch = bbknn_ch
    | filter{id, state -> state.leiden_resolution}
    // run leiden on the bbknn graph
    | leiden_cpu_or_gpu.run(
      fromState: [
        "input": "input",
        "obsp_connectivities": "obsp_connectivities",
        "obsm_name": "obs_cluster",
        "resolution": "leiden_resolution",
        "modality": "modality",
        "device_type": "device_type",
        "managed_memory": "managed_memory"
      ],
      toState: [
        "input": "output"
      ]
    )
    // move obsm leiden cluster dataframe to obs
    | move_obsm_to_obs.run(
      fromState:
        [
          "input": "input",
          "obsm_key": "obs_cluster",
          "modality": "modality",
        ],
      toState: ["input": "output"]
    )

  without_leiden_ch = bbknn_ch
    | filter{id, state -> !state.leiden_resolution}
  
  output_ch = with_leiden_ch.mix(without_leiden_ch)
    // run umap on the bbknn graph
    | umap_cpu_or_gpu.run(
      fromState: { id, state ->
       [
          "input": state.input,
          "uns_neighbors": state.uns_output,
          "obsm_output": state.obsm_umap,
          "modality": state.modality,
          "output": state.workflow_output,
          "output_compression": "gzip",
          "device_type": state.device_type,
          "managed_memory": state.managed_memory
       ]
      },
      toState: ["output": "output"]
    )
    | setState(["output"])

  emit:
  output_ch
}