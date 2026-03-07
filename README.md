# Yeast Genome Assembly & Annotation Pipeline

A Nextflow pipeline for **de novo assembly and annotation of a yeast genome** from Oxford Nanopore long reads, using the S288C reference strain as evidence. Takes raw FASTQ reads as input and produces a polished, chromosome-named, gene-annotated genome.

> **When to use this:** You have sequenced a yeast strain with Oxford Nanopore and want to go from raw reads all the way to an annotated genome — assembled, polished, quality-checked, and with gene predictions. This is a full end-to-end pipeline; if you already have an assembled genome and only need annotation, use the annotation-only pipeline instead.

---

## Overview

```
Raw Nanopore reads (FASTQ)
        │
        ▼
┌─────────────────────┐
│  (Optional) Subsample│  seqtk — downsample reads to a target number
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│    Read QC          │  NanoPlot — read length/quality plots and stats
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│   De novo Assembly  │  Flye — assembles contigs from raw Nanopore reads (~12 Mb target)
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│     Polishing       │  Racon — 2-pass error correction by remapping reads to assembly
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│  Chromosome Naming  │  minimap2 + custom Python — align contigs to S288C, rename to chrI, chrII, etc.
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│   Assembly QC       │  QUAST (stats), BUSCO (completeness), Bandage (graph), minimap2 (coverage)
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│   Gene Prediction   │  MAKER — uses S288C cDNA + proteins + Augustus to predict genes
└─────────────────────┘
        │
        ▼
┌─────────────────────┐
│Functional Annotation│  DIAMOND BLASTP against SwissProt + S288C proteins
└─────────────────────┘
        │
        ▼
  Final annotated genome (assembly FASTA, GFF3, proteins, transcripts)
```

---

## What it does

| Step | Tool | Description |
|------|------|-------------|
| Subsampling | seqtk | Optionally downsample reads to a fixed number before assembly |
| Read QC | NanoPlot | Generates read length/quality plots and summary statistics |
| Assembly | Flye | De novo assembly from raw Nanopore reads with 2 polishing iterations |
| Polishing | Racon | Two rounds of consensus correction by remapping reads to the draft assembly |
| Download references | wget | S288C chromosomes, cDNA, and proteins from SGD; SwissProt from UniProt |
| Chromosome alignment | minimap2 | Aligns polished contigs to S288C *chromosomes* to assign standard names (chrI, chrII, etc.) — the genome itself is not used for annotation |
| Chromosome renaming | custom Python | Renames contigs based on best alignment hits; generates dotplot |
| Assembly QC | QUAST | Assembly statistics (N50, contig count, size distribution, etc.) |
| Completeness QC | BUSCO | Gene completeness assessment against `saccharomycetes_odb10` |
| Graph QC | Bandage | Visualises the assembly graph to check for repeats and circularity |
| Coverage QC | minimap2 + samtools | Maps reads back to assembly; produces per-base coverage and sorted BAM |
| Gene prediction | MAKER + Augustus | Predicts genes using S288C *cDNA and proteins* as homology evidence, combined with Augustus ab initio prediction |
| Functional annotation | DIAMOND BLASTP | Assigns gene names/functions by homology against SwissProt + S288C *proteins* |
| Output formatting | custom Python | Formats final sequences and produces GFF3 with readable gene names |

---

## Where to run this

Run the pipeline from your **project directory** — a folder containing your `config.csv` and FASTQ reads. Results will be written there. Reference downloads are cached two levels up at `../../shared_resources/` and reused across projects.

Expected directory layout:
```
shared_resources/          ← Downloaded references cached here (shared across projects)

projects/
└── my_yeast_strain/       ← Run nextflow from here
    ├── config.csv
    └── reads.fastq.gz
```

---

## Input

A CSV config file (`config.csv`) in your project directory with two fields:

| Field | Description |
|-------|-------------|
| `reads_file` | Path to your raw Nanopore FASTQ file |
| `subsample` | Number of reads to subsample; set to `0` to use all reads |

Example:
```
reads_file,subsample
/path/to/reads.fastq.gz,0
```

---

## Output

All results are written to `results/final_results/` in your project directory:

```
final_results/
├── assembly/
│   ├── polished_assembly.fasta               # Racon-polished assembly (original contig names)
│   ├── polished_assembly.fasta.fai           # FASTA index
│   ├── polished_assembly_chr_names.fasta     # ← Assembly with standard chromosome names
│   └── dotplot.png                           # Dotplot of contigs vs S288C chromosomes
│
├── annotations/
│   ├── genes_with_names.gff3                 # ← Main annotation output (gene names from DIAMOND)
│   ├── proteins.fasta                        # Final annotated protein sequences
│   ├── transcripts.fasta                     # Final annotated transcript sequences
│   ├── maker_gff.all.gff3                    # Raw MAKER gene predictions
│   ├── diamond_results.tsv                   # Raw BLASTP hits
│   └── diamond_annotated_proteins.tsv        # Best annotation per protein
│
├── qc/
│   ├── busco/
│   │   ├── busco_summary.txt                 # Completeness summary (% complete/duplicated/missing)
│   │   └── busco_full_table.tsv              # Per-gene BUSCO results
│   ├── quast/
│   │   └── report.html                       # Interactive assembly quality report
│   ├── nanoplot/
│   │   ├── NanoPlot-report.html              # Read quality visualisation
│   │   └── NanoStats.txt                     # Read length and quality statistics
│   └── bandage/
│       ├── assembly_graph.png
│       └── assembly_graph.svg
│
└── coverage/
    ├── overlaps.sorted.bam                   # Reads mapped to assembly (for IGV)
    ├── overlaps.sorted.bam.bai               # BAM index
    ├── coverage_per_base.txt                 # Per-base depth
    └── coverage_report.txt                   # Coverage summary
```

> **Start here:** Open `polished_assembly_chr_names.fasta` + `genes_with_names.gff3` together in IGV for genome browser visualisation. Check `qc/busco/busco_summary.txt` first to assess genome completeness.

---

## Requirements

- Nextflow
- Flye
- Racon
- MAKER
- Augustus (with `saccharomyces` species model)
- DIAMOND
- minimap2
- samtools
- NanoPlot
- QUAST
- BUSCO (with `saccharomycetes_odb10` lineage)
- BandageNG
- seqtk
- Python 3
- wget

---

## Usage

```bash
# Navigate to your project directory (containing config.csv and main.nf)
cd projects/my_yeast_strain

# Run the pipeline
nextflow run main.nf
```
