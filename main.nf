include { validateParameters; samplesheetToList } from 'plugin/nf-schema'

// Include modules
include { READ_10X_COUNTS_MTX } from './modules/read-10x-counts-mtx.nf'
include { READ_10X_COUNTS_H5 } from './modules/read-10x-counts-h5.nf'
include { RNA_QC } from './modules/rna-qc.nf'
include { SCE_FILTER } from './modules/sce-filter.nf'
include { NORMALIZE_RNA_COUNTS_SE } from './modules/normalize-rna-counts-se.nf'
include { CHOOSE_RNA_HVGS_SE } from './modules/choose-rna-hvgs-se.nf'
include { RUN_PCA_SE } from './modules/run-pca-se.nf'
include { CLUSTER_GRAPH_SE } from './modules/cluster-graph-se.nf'
include { RUN_UMAP_SE } from './modules/run-umap-se.nf'
include { PLOT_COLDATA as PLOT_COLDATA_SUM } from './modules/plot-coldata.nf'
include { PLOT_COLDATA as PLOT_COLDATA_DETECTED } from './modules/plot-coldata.nf'

/*
* Pipeline parameters
*/
params {
    input: String? = null
    mitochondrial_prefix: String = 'MT-'
    mitochondrial_threshold: Float = 3.0
    n_pcs: Integer = 25
    neighbours: Integer = 15
    clustering_method: String = 'multilevel'
    clustering_resolution: Float = 1.0
    clustering_plot_reduced_dim: String = 'PCA'
    clustering_plot_width: Float = 7.0
    clustering_plot_height: Float = 5.0
    clustering_point_size: Float = 0.1
    plot_umap_width: Float = 7.0
    plot_umap_height: Float = 5.0
    plot_umap_point_size: Float = 1.0
    plot_pca_var_width: Float = 7.0
    plot_pca_var_height: Float = 5.0
    plot_qc_sum_width: Float = 3.0
    plot_qc_sum_height: Float = 5.0
    plot_qc_detected_width: Float = 3.0
    plot_qc_detected_height: Float = 5.0
    metadata_filters: String? = null
    outdir: String = 'results'
}

workflow {

    main:
    validateParameters()

    def samples = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
        .branch { meta, hdf5, matrix, barcodes, features ->
            hdf5: hdf5
                return tuple(meta, hdf5)
            mtx: true
                return tuple(meta, matrix, barcodes, features)
        }

    def counts = READ_10X_COUNTS_MTX(samples.mtx, samples.mtx.map { sample -> sample[0].id }).outfile
        .mix(READ_10X_COUNTS_H5(samples.hdf5, samples.hdf5.map { sample -> sample[0].id }).outfile)

    def qc = RNA_QC(counts, params.mitochondrial_prefix, params.mitochondrial_threshold)
    def metadataFilterFile = file(params.metadata_filters)
    def filterInput = qc.outfile.map { filterMeta, infile -> tuple(filterMeta, infile, metadataFilterFile) }
    def filtered = SCE_FILTER(filterInput)
    def normalized = NORMALIZE_RNA_COUNTS_SE(filtered.outfile)
    def hvgs = CHOOSE_RNA_HVGS_SE(normalized.outfile)
    def pcaInput = normalized.outfile.join(hvgs.hvgs)
    def pca = RUN_PCA_SE(
        pcaInput,
        params.n_pcs,
        params.plot_pca_var_width,
        params.plot_pca_var_height
    )
    def umap = RUN_UMAP_SE(
        pca.outfile,
        params.neighbours,
        params.plot_umap_width,
        params.plot_umap_height,
        params.plot_umap_point_size
    )
    def clustered = CLUSTER_GRAPH_SE(
        umap.outfile,
        params.neighbours,
        params.clustering_method,
        params.clustering_resolution,
        params.clustering_plot_reduced_dim,
        params.clustering_plot_width,
        params.clustering_plot_height,
        params.clustering_point_size
    )
    def sumPlot = PLOT_COLDATA_SUM(qc.outfile, 'sum', params.plot_qc_sum_width, params.plot_qc_sum_height)
    def detectedPlot = PLOT_COLDATA_DETECTED(qc.outfile, 'detected', params.plot_qc_detected_width, params.plot_qc_detected_height)

    publish:
    umap_plot = umap.plot_umap
    pca_var_explained_plot = pca.plot_var_explained
    clustered_h5ad = clustered.outfile
    clustering_plot = clustered.plot_clusters
    hvgs = hvgs.hvgs
    qc_table = qc.qc_table
    sum_plot = sumPlot.outfile
    detected_plot = detectedPlot.outfile
}

output {
    umap_plot {
        path { meta, _file -> "${meta.id}/umap" }
        mode 'copy'
    }
    pca_var_explained_plot {
        path { meta, _file -> "${meta.id}/pca" }
        mode 'copy'
    }
    clustered_h5ad {
        path { meta, _file -> "${meta.id}/clustered" }
        mode 'copy'
    }
    clustering_plot {
        path { meta, _file -> "${meta.id}/clustered" }
        mode 'copy'
    }
    hvgs {
        path { meta, _file -> "${meta.id}/hvgs" }
        mode 'copy'
    }
    qc_table {
        path { meta, _file -> "${meta.id}/qc/tables" }
        mode 'copy'
    }
    sum_plot {
        path { meta, _file -> "${meta.id}/qc/plot_sum" }
        mode 'copy'
    }
    detected_plot {
        path { meta, _file -> "${meta.id}/qc/plot_detected" }
        mode 'copy'
    }
}
