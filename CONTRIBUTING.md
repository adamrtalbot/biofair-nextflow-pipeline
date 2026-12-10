# Contributing

Thanks for your interest in contributing to the BioFAIR Nextflow pipeline.

## Before you start

- For a substantial change, open an issue first to discuss the proposed approach.
- Keep pull requests focused, and update the README when a change affects pipeline behavior, parameters, inputs, or outputs.
- Do not commit generated run files from `.nextflow/`, `work/`, `results/`, or `.nextflow.log*`.
- The modules in `modules/` are copied from upstream Bioconductor-related repositories. Do not edit them manually; any change should be made through the upstream package to update all wrappers via the BiocJobs action.

## Adding or updating a module

The [BiocJobs developer guide](https://github.com/almahmoud/BiocJobs/blob/main/docs/developer-guide.md) describes the step-by-step process from writing the pair of YAML file and R script required for each module to the generation of the wrappers themselves, including the Nextflow module file.

Primarily addressed to the maintainer of the relevant Bioconductor package, the main thing it doesn't mention is the need to first clone the repository of the package locally, to add, edit, and commit the necessary files.

To illustrate the process, here is a list of pull requests made to the upstream Bioconductor repositories, to create the modules in this pipeline:

- [DropletUtils](https://github.com/MarioniLab/DropletUtils/compare/devel...kevinrue:DropletUtils:kra-read10xcounts-split?expand=1)
- [scrapper](https://github.com/libscran/scrapper/compare/master...kevinrue:scrapper:biofair-biocjobs?expand=1)
- [scater](https://github.com/alanocallaghan/scater/compare/devel...kevinrue:scater:biofair-biocjobs?expand=1)
- [SingleCellExperiment](https://github.com/drisso/SingleCellExperiment/compare/master...kevinrue:SingleCellExperiment:refs/heads/biofair-biocjobs?expand=1)

## Running the pipeline tests

The tests in `tests/main.nf.test` run both supported input modes with [nf-test](https://www.nf-test.com/) and Docker, and check that invalid parameters are rejected. To run them locally, install Nextflow, nf-test and Docker, then run from the repository root:

```bash
nf-test test
```

Each test compares its outputs with the snapshot in `tests/main.nf.test.snap`. If a change alters the outputs on purpose, review the difference, then update the snapshot:

```bash
nf-test test --update-snapshot
```

## Submitting a pull request

1. Create a branch for your change.
2. Make the change and run the relevant pipeline checks.
3. Open a pull request describing the motivation, the changes made, and the checks you ran. Include or link any related issue.
4. Respond to review feedback and update the pull request as needed.