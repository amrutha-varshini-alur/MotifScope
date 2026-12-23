# MotifScope

**Explore predicted transcription factor binding sites at nucleotide resolution.**  
Amrutha Varshini Alur · R · Ensembl · JASPAR · MEME Suite

[Open the interactive demo](https://amrutha-varshini-alur.github.io/Amrutha-Varshini-Alur/motifscope.html) · [Download the standalone HTML](https://raw.githubusercontent.com/amrutha-varshini-alur/MotifScope/main/examples/demo.html)

Try selecting the overlapping bases at positions 16–19, then filter by motif or q-value and export the visible rows. The demo uses invented motif labels, a randomly generated sequence and illustrative statistics. It is a visualization fixture, independent of any biological experiment.

## How it works

```mermaid
flowchart LR
 A[Gene and species] --> B[Ensembl region]
 C[Factor names and species] --> D[JASPAR CORE matrices]
 B --> E[FIMO scans]
 D --> E
 E --> F[Interactive HTML and TSV]
```

The workflow retrieves an oriented gene-boundary window and looks for unique exact motif names. Each motif runs separately. The report links individual bases to overlapping matches and includes strand, sequence, score, p-value and q-value. A run manifest records matrix IDs, region, threshold and software versions.

## Quick start

Open [examples/demo.html](examples/demo.html) locally in a browser with JavaScript enabled. The demo works offline. To work with the R code, run from the project root on Linux or inside WSL with Conda installed.

```sh
conda env create -f environment.yml
conda activate motifscope
Rscript tests/report.R
```

Alternatively, build the Docker image and run the offline checks.

```sh
docker build -t motifscope .
docker run --rm motifscope
```

For a live run, supply your own public gene symbol, Ensembl species and vector of JASPAR factor names in R. The example below expects those variables to be defined.

```r
source("run_pipeline.R")
run_tfbs_pipeline(gene_symbol = symbol, species = organism, tf_names = factors,
                  work_dir = "results")
```

Use a fresh output directory. Live queries send the supplied gene and motif names to the respective services. Keep sensitive analyses offline. The default window includes 1,000 upstream bases and 100 bases beginning at the gene boundary. A gene boundary is a proxy for a transcription start site and may differ across transcripts. The motif species defaults to the input species. Named taxonomy mappings cover human, mouse, rat and zebrafish. Motif availability varies. Ambiguous or incomplete lookups stop the run.

## Reading the output

- **report.html** contains the self-contained viewer. Coordinates are one-based and inclusive on the oriented input sequence.
- **run.json** records the inputs and settings. Retain the FASTA, matrices and per-scan TSVs with this file for reproducibility.
- **scan-*/fimo.tsv** contains individual scan results. The default p-value cutoff is 0.0001. Q-values apply within each individual scan. A motif match does not establish occupancy or regulation.

## Validation and scope

The offline test exercises report generation with [synthetic inputs](examples/fixture.json), including empty results and invalid coordinates. Live service responses, the container build and end-to-end FIMO execution require separate verification. The viewer uses a shared [HTML template](R/report.html).

[Ensembl REST](https://rest.ensembl.org/) · [JASPAR](https://jaspar.elixir.no/) · [FIMO documentation](https://meme-suite.org/meme/doc/fimo.html)
