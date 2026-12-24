# UniScFlow 1.0.0

UniScFlow provides accession-based reconstruction and STAR-based remapping of public sc-/snRNA-seq inputs.

## Release scope

- public PRJNA/GSE scope reconstruction and run-complete input recovery
- metadata plus FASTQ or eligible submitted-BAM inspection
- 25 named platform profiles
- automatic STARsolo or STAR plus featureCounts routes for supported inputs
- explicit recognized-stop and out-of-scope terminal outcomes
- conservative, warning-only multiplex assessment
- auditable input, mapper, warning, halt, and provenance manifests

## Reproducible identifiers

- software version: `1.0.0`
- [UniScFlow paper on bioRxiv](https://www.biorxiv.org/content/10.64898/2026.12.16.774425v1) — DOI [10.64898/2026.12.16.774425](https://doi.org/10.64898/2026.12.16.774425)
- Reserved Zenodo DOI for the software archive: `10.5281/zenodo.24828961`
- source license: BSD-3-Clause

Record the full Git commit of the checkout and, for Docker runs, build the image from that checkout with `docker/build_current_image.sh`, which records the commit in the image. Genome references, STAR indices, Cell Ranger resources, and public sequencing data are not redistributed in the image.
