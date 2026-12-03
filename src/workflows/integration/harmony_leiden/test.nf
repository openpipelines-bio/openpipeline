nextflow.enable.dsl=2

include { harmony_leiden } from params.rootDir + "/target/nextflow/workflows/integration/harmony_leiden/main.nf"

params.resources_test = params.rootDir + "/resources_test"

workflow test_wf {

  resources_test = file(params.resources_test)

  output_ch = 
    Channel.fromList([
      [
        id: "simple_execution_test",
        input: resources_test.resolve("pbmc_1k_protein_v3/pbmc_1k_protein_v3_mms.h5mu"),
        layer: "log_normalized",
        obs_covariates: "sample_id",
        embedding: "X_pca",
        leiden_resolution: [1.0, 0.25],
        output: "foo.final.h5mu"
      ],
      [
        id: "no_leiden_resolutions_test",
        input: resources_test.resolve("pbmc_1k_protein_v3/pbmc_1k_protein_v3_mms.h5mu"),
        layer: "log_normalized",
        obs_covariates: "sample_id",
        embedding: "X_pca",
        leiden_resolution: []
      ]
    ])
    | map{ state -> [state.id, state] }
    | harmony_leiden
    | view { output ->
      assert output.size() == 2 : "Outputs should contain two elements; [id, state]"

      // check id
      def id = output[0]
      assert id.endsWith("_test")

      // check output
      def state = output[1]
      assert state instanceof Map : "State should be a map. Found: ${state}"
      assert state.containsKey("output") : "Output should contain key 'output'."
      assert state.output.isFile() : "'output' should be a file."
      assert state.output.toString().endsWith(".h5mu") : "Output file should end with '.h5mu'. Found: ${state.output}"

      "Output: $output"
    }
    | toSortedList({a, b -> a[0] <=> b[0]})
    | map { output_list ->
      assert output_list.size() == 2 : "output channel should contain 2 events"
      assert output_list.collect{it[0]} == ["no_leiden_resolutions_test", "simple_execution_test"]
    }
}


workflow test_wf2 {

  resources_test = file(params.resources_test)

  output_ch = 
    Channel.fromList([
      [
        id: "test_output_arg",
        input: resources_test.resolve("pbmc_1k_protein_v3/pbmc_1k_protein_v3_mms.h5mu"),
        layer: "log_normalized",
        obs_covariates: "sample_id",
        embedding: "X_pca",
        leiden_resolution: [1.0, 0.25],
        output: "foo.final.h5mu",
      ]
    ])
    | map{ state -> [state.id, state] }
    | harmony_leiden
    | view { output ->
      assert output.size() == 2 : "Outputs should contain two elements; [id, state]"

      // check output
      def state = output[1]
      assert state instanceof Map : "State should be a map. Found: ${state}"
      assert state.containsKey("output") : "Output should contain key 'output'."
      assert state.output.isFile() : "'output' should be a file."
      assert state.output.toString().endsWith("foo.final.h5mu") : "Output file should end with '.h5mu'. Found: ${state.output}"

      "Output: $output"
    }
    | toSortedList({a, b -> a[0] <=> b[0]})
    | map { output_list ->
      assert output_list.size() == 1 : "output channel should contain 1 events"
      assert output_list.collect{it[0]} == ["test_output_arg"]
    }
}

workflow test_tiledb_wf {

  resources_test = file(params.resources_test)

  output_ch = Channel.fromList([
      [
        id: "tiledb_test",
        tiledb_input_uri: "s3://openpipelines-data/tiledb/pbmc_1k_protein_v3_mms",
        tiledb_s3_region: "eu-west-3",
        layer: "log_normalized",
        obs_covariates: "sample_id",
        obsm_integrated: "X_pca_integrated_tiledb_test",
        obsm_umap: "X_leiden_harmony_umap_tiledb_test",
        obs_cluster: "harmony_integration_leiden_tiledb_test",
        output_model: "simple_execution_test_model/",
        output_tiledb: "tiledb_out",
        tiledb_s3_no_sign_request: true
      ],
    ])
    | map{ state -> [state.id, state] }
    | harmony_leiden
    | view { output ->
      assert output.size() == 2 : "Outputs should contain two elements; [id, state]"

      // check id
      def id = output[0]
      assert id.endsWith("_test")

      // check output
      def state = output[1]
      assert state instanceof Map : "State should be a map. Found: ${state}"
      assert state.containsKey("output") : "Output should contain key 'output'."
      assert state.output.isFile() : "'output' should be a file."
      assert state.output.toString().endsWith(".h5mu") : "Output file should end with '.h5mu'. Found: ${state.output}"

      // check tiledb output
      assert state.containsKey("output_tiledb") : "Output should contain key 'output_tiledb'."
      assert state.output_tiledb.isDirectory() : "'output_tiledb' should be a directory."

      "Output: $output"
    }
    | toSortedList({a, b -> a[0] <=> b[0]})
    | map { output_list ->
      assert output_list.size() == 1 : "output channel should contain 1 events"
      assert output_list.collect{it[0]} == ["tiledb_test"]
    }
}

// Exercises the GPU (rapids-singlecell) implementations selected with
// '--device_type gpu'. Requires a CUDA-capable NVIDIA GPU, so this entrypoint is
// listed under 'info.gpu_tests' in config.vsh.yaml and skipped by the GitHub Actions CI.
workflow test_gpu_wf {

  resources_test = file(params.resources_test)

  output_ch = Channel.fromList([
      [
        id: "gpu_execution_test",
        input: resources_test.resolve("pbmc_1k_protein_v3/pbmc_1k_protein_v3_mms.h5mu"),
        layer: "log_normalized",
        obs_covariates: "sample_id",
        embedding: "X_pca",
        // The input already holds 'X_pca_integrated' and the GPU Harmony
        // component does not overwrite an existing .obsm key by default.
        obsm_integrated: "X_pca_int",
        leiden_resolution: [1.0],
        output: "foo.final.h5mu",
        device_type: "gpu"
      ]
    ])
    | map{ state -> [state.id, state] }
    | harmony_leiden
    | view { output ->
      assert output.size() == 2 : "Outputs should contain two elements; [id, state]"

      def id = output[0]
      assert id == "gpu_execution_test"

      def state = output[1]
      assert state instanceof Map : "State should be a map. Found: ${state}"
      assert state.containsKey("output") : "Output should contain key 'output'."
      assert state.output.isFile() : "'output' should be a file."
      assert state.output.toString().endsWith(".h5mu") : "Output file should end with '.h5mu'. Found: ${state.output}"

      "Output: $output"
    }
    | toSortedList({a, b -> a[0] <=> b[0]})
    | map { output_list ->
      assert output_list.size() == 1 : "output channel should contain 1 event"
      assert output_list.collect{it[0]} == ["gpu_execution_test"]
    }
}
