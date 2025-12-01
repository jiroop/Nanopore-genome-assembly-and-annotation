# Nanopore Genome Assembly and Annotation Pipeline

A comprehensive Nextflow pipeline for assembling and annotating genomes from Oxford Nanopore long-read sequencing data. This pipeline is designed to work with pre-downloaded FASTQ files organized in separate assembly directories.

## Features

- **Flexible Read Input**: Works with pre-downloaded compressed FASTQ files (no automatic SRA downloads)
- **Optional Subsampling**: Quickly test assembly parameters on a subset of reads
- **Assembly**: High-quality genome assembly using Flye de novo assembler
- **Polishing**: 2-pass error correction with Racon to improve accuracy
- **Chromosome Assignment**: Automatically assigns contig names based on homology to S. cerevisiae S288C reference chromosomes
- **Comparative Genomics**: Generates dotplot visualizations comparing your assembly to the S288C reference genome
- **Quality Control**:
  - NanoPlot: Read quality and statistics visualization
  - QUAST: Assembly quality metrics and statistics
  - BUSCO: Genome completeness assessment
  - Bandage: Assembly graph visualization
  - Coverage analysis: Per-base coverage depth and mapping statistics
- **Annotation**:
  - Gene prediction with MAKER + Augustus
  - Protein homology annotation with Diamond/SwissProt
  - Integration of RNA-seq and protein evidence
  - Automatic gene naming based on S288C homologs
  - Filtered GFF3 output with only gene, mRNA, and CDS features
- **Organized Results**: Comprehensive final output directory with assembly, annotations, QC reports, and evidence files
- **Shared Resources**: Reference data and annotation databases are cached and reused across assemblies

## Requirements

- **Nextflow** >= 25.04.7
- **Conda** or **Mamba** (for dependency management)
- **Sufficient disk space** (≥150 GB recommended for intermediate files)
- **Memory**: 16 GB+ recommended
- **Pre-downloaded FASTQ.gz files** for your assemblies

## Installation

### 1. Clone the Repository
```bash
git clone https://github.com/jiroop/nanopore_genome_assembly_with_fastq_download.git
cd nanopore_genome_assembly_with_fastq_download
```

### 2. Install Nextflow (if not already installed)
```bash
curl -s https://get.nextflow.io | bash
chmod +x nextflow
./nextflow version
```

Or install via conda:
```bash
conda install -c bioconda nextflow
```

### 3. Prepare Your Project Directory Structure

Create a new directory for your project:
```bash
mkdir ~/my_genome_project
cd ~/my_genome_project
```

Then create the folder structure:
```bash
mkdir -p assemblies/assembly_1/fastq
mkdir -p assemblies/assembly_2/fastq
mkdir -p shared_resources

# Copy the pipeline folder
cp -r /path/to/nanopore_genome_assembly_with_fastq_download/pipeline ./
```

Your final structure should look like:
```
my_genome_project/
├── pipeline/              # The cloned pipeline code
│   ├── pipeline.nf
│   ├── modules/
│   ├── bin/
│   │   ├── plot_dotplot.py
│   │   ├── assign_contig_names_to_chromosomes.py
│   │   └── format_final_CDS_and_transcript_seqs.py
│   └── nextflow.config
├── shared_resources/      # Will be auto-created by pipeline
│   ├── reference/
│   └── diamond_annotation/
└── assemblies/
    ├── assembly_1/
    │   ├── config.csv
    │   └── fastq/
    │       └── reads.fastq.gz
    ├── assembly_2/
    │   ├── config.csv
    │   └── fastq/
    │       └── reads.fastq.gz
    └── assembly_3/
        ├── config.csv
        └── fastq/
            └── reads.fastq.gz
```

## Quick Start

### Step 1: Place Your FASTQ Files

Copy your compressed FASTQ files into each assembly's fastq directory:
```bash
cp /path/to/your/reads.fastq.gz assemblies/assembly_1/fastq/
```

**Important**: Files must be compressed (.fastq.gz, not .fastq)

### Step 2: Create Configuration File

Create a `config.csv` file in each assembly directory:
```bash
cat > assemblies/assembly_1/config.csv << 'EOF'
reads_file,subsample
fastq/reads.fastq.gz,50000
EOF
```

**Parameters**:
- `reads_file`: Relative path to your FASTQ file (relative to the assembly directory)
- `subsample`: Number of reads to subsample for faster testing (0 = use all reads)

### Step 3: Run the Pipeline

From within an assembly directory:
```bash
cd assemblies/assembly_1
nextflow run ../../pipeline/pipeline.nf -profile mac
```

Replace `mac` with your appropriate profile:
- `mac`: macOS (local execution)
- `linux`: Linux/other systems (local execution)
- `cluster`: HPC cluster (requires additional configuration)

The pipeline will:
1. Optionally subsample reads if specified
2. Run quality control on reads (NanoPlot)
3. Assemble the genome (Flye)
4. Polish the assembly (Racon, 2 passes)
5. Download S288C reference chromosomes
6. Align contigs to S288C chromosomes
7. Assign chromosome names to contigs based on best alignment
8. Generate dotplot visualization against S288C reference
9. Assess assembly quality (QUAST, BUSCO, coverage)
10. Annotate genes (MAKER)
11. Annotate proteins (Diamond/SwissProt)
12. Assign gene names based on S288C homologs
13. Filter and format final annotations (genes, mRNA, CDS only)
14. Organize all results

### Step 4: View Results

Results will be in `assemblies/assembly_1/results/final_results/`:
```
final_results/
├── assembly/
│   ├── polished_assembly.fasta          # Original polished assembly
│   └── polished_assembly_chr_names.fasta # Assembly with chromosome names assigned
├── annotations/
│   ├── genes.gff3                       # Annotated genes (filtered: gene, mRNA, CDS only)
│   ├── proteins.fasta                   # Predicted protein sequences with gene names
│   └── transcripts.fasta                # Predicted transcript sequences with gene names
├── qc/
│   ├── busco/                           # BUSCO completeness assessment
│   ├── quast/                           # Assembly quality metrics
│   ├── nanoplot/                        # Read quality reports
│   ├── bandage/                         # Assembly graph visualization
│   └── dotplot.png                      # Dotplot vs S288C reference genome
├── coverage/                             # BAM file and coverage statistics
├── annotation_evidence/                 # Diamond annotation results
└── MANIFEST.txt                         # Detailed file guide
```

## New Features Explained

### Chromosome Name Assignment

The pipeline aligns your assembled contigs to the S. cerevisiae S288C reference genome and automatically assigns chromosome names:

- Each contig is named after the S288C chromosome it has the longest alignment to
- Naming format: `chrI`, `chrII`, `chrIII`, etc. (matching S288C nomenclature)
- If a contig doesn't align well to any chromosome, it retains its original name
- Both the original assembly and renamed assembly are saved

**Output files**:
- `polished_assembly.fasta` - Original contig names
- `polished_assembly_chr_names.fasta` - Contigs renamed to chromosome identifiers

### Dotplot Visualization

A dotplot is generated comparing your assembly to the S288C reference genome:

- **Perfect alignment**: Would appear as a diagonal line
- **Forward alignments**: Blue lines
- **Reverse alignments**: Red lines (indicates inverted regions)
- **Chromosomal rearrangements**: Visible as deviations from the diagonal
- Contigs are ordered to maximize alignment with the reference

**Output file**: `qc/dotplot.png`

This visualization helps you:
- Assess overall genome structure similarity to S288C
- Identify large-scale rearrangements or inversions
- Verify chromosome assignments
- Detect potential assembly errors

### Gene Name Assignment

The pipeline now assigns biologically meaningful gene names to your annotations:

- Genes are named based on their best homolog in the S288C reference genome
- Uses Diamond BLAST results to find top matches
- Gene names appear in both the GFF3 file and sequence headers
- Only high-confidence matches receive gene names

**Example GFF3 entry**:
```
chrI    MAKER   gene    1000    2500    .    +    .    ID=gene1;Name=YAL001C
chrI    MAKER   mRNA    1000    2500    .    +    .    ID=mRNA1;Parent=gene1;Name=YAL001C
chrI    MAKER   CDS     1000    2500    .    +    0    ID=CDS1;Parent=mRNA1;Name=YAL001C
```

**Example FASTA header**:
```
>mRNA1 YAL001C
```

### Filtered GFF3 Output

The final GFF3 file is filtered to include only essential features:
- **gene**: Gene boundaries
- **mRNA**: Transcript models
- **CDS**: Coding sequences

This removes:
- Exon/intron features (redundant with CDS)
- Match/match_part features (evidence alignments)
- Other intermediate MAKER features

The result is a cleaner, more standard-compliant GFF3 file suitable for:
- Genome browsers (IGV, JBrowse)
- Downstream analysis tools
- Visualization and sharing

## Configuration Examples

### Small Test Assembly (Quick)
```csv
reads_file,subsample
fastq/reads.fastq.gz,10000
```

Runtime: ~30-45 minutes

### Full Assembly (Comprehensive)
```csv
reads_file,subsample
fastq/reads.fastq.gz,0
```

Runtime: 2-6 hours depending on genome size

### Medium Assembly (Balanced)
```csv
reads_file,subsample
fastq/reads.fastq.gz,100000
```

Runtime: 1-2 hours

## Running Multiple Assemblies

You can run assemblies sequentially:
```bash
for assembly in assembly_1 assembly_2 assembly_3; do
    cd assemblies/$assembly
    nextflow run ../../pipeline/pipeline.nf -profile mac -resume
    cd ../..
done
```

Or use `-resume` to continue from where a previous run left off:
```bash
cd assemblies/assembly_1
nextflow run ../../pipeline/pipeline.nf -profile mac -resume
```

The first run will be slowest because it downloads reference data and builds conda environments. Subsequent runs reuse these shared resources.

## Using Results in IGV

1. Open **IGV** (Integrative Genomics Viewer)
2. Load genome: `assemblies/assembly_1/results/final_results/assembly/polished_assembly_chr_names.fasta`
3. Load annotations: `assemblies/assembly_1/results/final_results/annotations/genes.gff3`
4. Load coverage: `assemblies/assembly_1/results/final_results/coverage/overlaps.sorted.bam`

Now your genome will display with proper chromosome names (chrI, chrII, etc.) and genes will be labeled with their S288C homolog names where available!

## Pipeline Workflow
```
Channel: reads (local FASTQ file)
    ↓
[Optional] SUBSAMPLE_READS
    ↓
QC_NANOPLOT (read quality assessment)
    ↓
FLYE_ASSEMBLY (de novo assembly)
    ↓
QC_BANDAGE (visualize assembly graph)
    ↓
POLISH_RACON (2-pass error correction)
    ↓
DOWNLOAD_S288C_CHROMOSOMES (download reference genome)
    ↓
ALIGN_CHROMOSOMES (align contigs to S288C reference)
    ↓
ASSIGN_CHROMOSOME_NAMES (rename contigs + generate dotplot)
    ↓
QC_COVERAGE (map reads back to assembly)
    ↓
QC_QUAST (assembly quality metrics)
    ↓
QC_BUSCO (completeness assessment)
    ↓
DOWNLOAD_S288C_CDNA & DOWNLOAD_S288C_PROTEINS (download reference data)
    ↓
ANNOTATE_MAKER (gene prediction with evidence)
    ↓
MERGE_MAKER_OUTPUT (consolidate annotations)
    ↓
CREATE_DIAMOND_DB (build protein search database)
    ↓
ANNOTATE_DIAMOND (annotate proteins)
    ↓
SEQUENCE_ANNOTATION_PYTHON (assign gene names + filter GFF)
    ↓
COLLECT_FINAL_RESULTS (organize outputs)
```

## Output Files Guide

| Location | File | Description |
|----------|------|-------------|
| `assembly/` | `polished_assembly.fasta` | Final genome assembly (original names) |
| `assembly/` | `polished_assembly_chr_names.fasta` | Final assembly with chromosome names |
| `assembly/` | `polished_assembly.fasta.fai` | FASTA index file |
| `annotations/` | `genes.gff3` | Filtered annotations with gene names (gene, mRNA, CDS only) |
| `annotations/` | `proteins.fasta` | Predicted protein sequences with gene names |
| `annotations/` | `transcripts.fasta` | Predicted transcript sequences with gene names |
| `qc/busco/` | `busco_summary.txt` | BUSCO completeness assessment |
| `qc/quast/` | `report.html` | Interactive QUAST report |
| `qc/nanoplot/` | `NanoPlot-report.html` | Read quality report |
| `qc/bandage/` | `assembly_graph.svg` | Assembly graph (interactive) |
| `qc/` | `dotplot.png` | Dotplot vs S288C reference genome |
| `coverage/` | `overlaps.sorted.bam` | Read alignments (for IGV) |
| `coverage/` | `coverage_per_base.txt` | Per-base coverage depth |
| `annotation_evidence/` | `diamond_results.tsv` | Protein homology annotations |

## Interpreting the Dotplot

The dotplot (`qc/dotplot.png`) shows how your assembly aligns to the S288C reference:

**What to look for**:
- **Diagonal blue line**: Perfect forward alignment (expected for closely related strains)
- **Diagonal red line**: Reverse alignment (chromosomal inversion)
- **Horizontal/vertical shifts**: Insertions or deletions
- **Breaks in diagonal**: Chromosomal rearrangements
- **Multiple lines per chromosome**: Duplications or mis-assemblies

**Example interpretations**:
- Clean diagonal = high-quality assembly with conserved structure
- Scattered points = distant evolutionary relationship or assembly issues
- Red segments = legitimate inversions or potential assembly orientation errors

## Troubleshooting

### "File provided doesn't exist or the path is incorrect"

Make sure:
- Your FASTQ file is compressed (`.fastq.gz`, not `.fastq`)
- The path in `config.csv` is correct relative to the assembly directory
- The file actually exists: `ls -lh fastq/`

### Pipeline takes too long / times out

Try subsampling first to test:
```csv
reads_file,subsample
fastq/reads.fastq.gz,10000
```

### Out of memory errors

Reduce CPU/memory allocation in `nextflow.config` or use fewer threads

### Resume failed pipeline

Use the `-resume` flag to continue from where it stopped:
```bash
nextflow run ../../pipeline/pipeline.nf -profile mac -resume
```

### Clear cache and restart
```bash
rm -rf results/ work/ .nextflow* /tmp/nextflow-work
nextflow run ../../pipeline/pipeline.nf -profile mac
```

### Contigs not getting chromosome names

Check that:
- S288C reference downloaded successfully (look in `shared_resources/reference/`)
- Alignment PAF file is not empty
- Your assembly is reasonably similar to S288C (works best for S. cerevisiae strains)

### Gene names not appearing in annotations

Verify that:
- Diamond annotation completed successfully
- MAKER produced valid gene predictions
- Check `annotation_evidence/diamond_results.tsv` for matches

## Performance Notes

- **First run**: 1-3 hours (includes downloading reference data and building environments)
- **Subsequent runs**: 30 minutes - 2 hours (reuses cached resources)
- **Subsampled assemblies** (10,000-50,000 reads): 30-45 minutes
- **Full assemblies** (100,000+ reads): 2-6 hours
- **Shared resources are cached** in `shared_resources/` and reused across all assemblies
- **Chromosome alignment and naming**: Adds ~5-10 minutes to runtime

## Requirements for Quality Annotations

For best results:
- High-quality draft assembly (high N50, low error rate)
- Sufficient read depth (≥20x coverage recommended)
- Assembly from S. cerevisiae or closely related species (for chromosome naming)
- Reference genome from related organism (currently uses S. cerevisiae S288C)

## Adapting for Non-Yeast Organisms

The pipeline is optimized for S. cerevisiae but can be adapted for other organisms:

**To use a different reference genome**:
1. Modify `modules/download/main.nf` to download your reference chromosomes
2. Update `modules/download/main.nf` for appropriate cDNA and protein references
3. Modify `modules/diamond/main.nf` for your protein database
4. Adjust chromosome naming logic in `bin/assign_contig_names_to_chromosomes.py`

**Note**: Gene name assignment and chromosome naming work best when:
- Your organism is closely related to the reference
- Reference annotations are high-quality
- Synteny is reasonably conserved

## Citation

If you use this pipeline, please cite the following tools:

- **Flye**: Kolmogorov et al. (2019) Nat Biotechnol. doi:10.1038/s41587-019-0072-8
- **Racon**: Vaser et al. (2017) Genome Biol. doi:10.1186/s13059-017-1432-7
- **MAKER**: Campbell et al. (2014) Genome Biol. doi:10.1186/gb-2014-15-6-r97
- **Diamond**: Buchfink et al. (2021) Nat Methods. doi:10.1038/s41592-021-01101-x
- **BUSCO**: Simão et al. (2015) Bioinformatics. doi:10.1093/bioinformatics/btv351
- **QUAST**: Gurevich et al. (2013) Bioinformatics. doi:10.1093/bioinformatics/btt086
- **NanoPlot**: De Coster et al. (2023) Bioinformatics. doi:10.1093/bioinformatics/btac221
- **Minimap2**: Li, H. (2018) Bioinformatics. doi:10.1093/bioinformatics/bty191