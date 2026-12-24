# Third-Party Notices

UniScFlow's original source code is licensed under the BSD 3-Clause License.
Third-party software and resources retain their respective licenses and are not
relicensed by the UniScFlow license.

UniScFlow is designed to run public scRNA-seq reprocessing without redistributing Cell Ranger.

## Software Installed In The Conda Environment And Docker Image

The tools below are not redistributed in this repository. `environment.yml` and
the `Dockerfile` install them from the Bioconda and conda-forge channels; the R
packages are conda-forge builds of CRAN packages. Each tool is used under its own
license.

- STAR / STARsolo 2.7.10b (https://github.com/alexdobin/STAR): MIT License
- Subread, which provides featureCounts (https://subread.sourceforge.net): GPL-3.0
- samtools (https://github.com/samtools/samtools): MIT/Expat License
- SRA Toolkit (https://github.com/ncbi/sra-tools): Public Domain (United States Government work)
- Salmon (https://github.com/COMBINE-lab/salmon): BSD-3-Clause
- R (https://www.r-project.org): GPL-2.0-or-later
- R packages readr, dplyr and stringr (CRAN): MIT License
- GNU Parallel (https://www.gnu.org/software/parallel): GPL-3.0-or-later
- pigz (https://zlib.net/pigz): zlib License
- GNU Wget (https://www.gnu.org/software/wget): GPL-3.0-or-later
- Python 3.10 (https://www.python.org): Python Software Foundation License
- pandas (https://pandas.pydata.org): BSD-3-Clause
- tomli (https://github.com/hukkin/tomli): MIT License

The Docker image is built on `mambaorg/micromamba` (Apache-2.0) and adds Debian
packages, including Bash, coreutils, curl, Git, jq, tini and util-linux, under
their respective licenses.

## Cell Ranger

Cell Ranger is not included in this repository or in the UniScFlow Docker image. Optional legacy Cell Ranger commands require a user-provided Cell Ranger installation or container and must be used according to 10x Genomics' license terms.

## Barcode Whitelists And References

Barcode whitelist files and genome references are not redistributed. Users should provide whitelist, FASTA, and GTF files from sources they are licensed to use.
