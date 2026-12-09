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

    def samplesOut = qc.qc_table
        .join(sumPlot.outfile, remainder: true)
        .join(detectedPlot.outfile, remainder: true)
        .join(hvgs.hvgs, remainder: true)
        .join(pca.plot_var_explained, remainder: true)
        .join(umap.plot_umap, remainder: true)
        .join(clustered.outfile, remainder: true)
        .join(clustered.plot_clusters, remainder: true)
        .map { meta, qcTable, sumPdf, detectedPdf, hvgList, pcaPdf, umapPdf, h5ad, clustersPdf ->
            meta + [
                qc_table: qcTable,
                sum_plot: sumPdf,
                detected_plot: detectedPdf,
                hvgs: hvgList,
                pca_var_explained_plot: pcaPdf,
                umap_plot: umapPdf,
                clustered_h5ad: h5ad,
                clustering_plot: clustersPdf
            ]
        }

    publish:
    samples = samplesOut
}

output {
    samples {
        path { sample ->
            sample.qc_table >> "${sample.id}/qc/tables/"
            sample.sum_plot >> "${sample.id}/qc/plot_sum/"
            sample.detected_plot >> "${sample.id}/qc/plot_detected/"
            sample.hvgs >> "${sample.id}/hvgs/"
            sample.pca_var_explained_plot >> "${sample.id}/pca/"
            sample.umap_plot >> "${sample.id}/umap/"
            sample.clustered_h5ad >> "${sample.id}/clustered/"
            sample.clustering_plot >> "${sample.id}/clustered/"
        }
        mode 'copy'
        index {
            path 'samples.csv'
            header true
        }
    }
}
