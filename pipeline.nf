#!/usr/bin/env nextflow

// Pipeline parameters

params.outdir = 'results'
params.genome_size = '12m'
params.shared_outdir = '../../shared_resources'

// Parse config.csv to get reads_file and subsample
def parseConfig(csv_file) {
    def line = new File(csv_file).readLines()[1]
    def values = line.split(',')*.trim()
    return [reads_file: values[0], subsample: values[1].toInteger()]
}

// Module INCLUDE statements
include { SUBSAMPLE_READS } from './modules/seqtk/main.nf'
include { QC_NANOPLOT } from './modules/nanoplot/main.nf'   
include { FLYE_ASSEMBLY } from './modules/flye/main.nf'
include { QC_QUAST } from './modules/quast/main.nf'
include { QC_BANDAGE } from './modules/bandage/main.nf'
include { QC_BUSCO } from './modules/busco/main.nf'
include { DOWNLOAD_S288C_CDNA } from './modules/download/main.nf'
include { DOWNLOAD_S288C_PROTEINS } from './modules/download/main.nf'
include { CREATE_DIAMOND_DB } from './modules/diamond/main.nf'
include { ANNOTATE_DIAMOND } from './modules/diamond/main.nf'
include { ANNOTATE_MAKER } from './modules/maker/main.nf'
include { MERGE_MAKER_OUTPUT } from './modules/maker/main.nf'
include { SEQUENCE_ANNOTATION_PYTHON } from './modules/custom_annotation/main.nf'
include { POLISH_RACON } from './modules/racon/main.nf'
include { QC_COVERAGE } from './modules/minimap2/main.nf'
include { COLLECT_FINAL_RESULTS } from './modules/final_collection/main.nf'
include { DOWNLOAD_S288C_CHROMOSOMES } from './modules/download/main.nf'
include { ALIGN_CHROMOSOMES } from './modules/minimap2/main.nf'
include { ASSIGN_CHROMOSOME_NAMES } from './modules/custom_annotation/main.nf'

// Primary workflow definition
workflow {

    def config = parseConfig('config.csv')
    def reads_file = config.reads_file
    def subsample = config.subsample

    reads_ch = channel.fromPath(reads_file)

    if (subsample > 0) {
        SUBSAMPLE_READS(reads_ch, subsample)
        reads_to_use = SUBSAMPLE_READS.out.reads
    } else {
        reads_to_use = reads_ch
    }

    DOWNLOAD_S288C_CHROMOSOMES()

    QC_NANOPLOT(reads_to_use)   

    FLYE_ASSEMBLY(reads_to_use)

    QC_BANDAGE(FLYE_ASSEMBLY.out.assembly_graph)

    POLISH_RACON(FLYE_ASSEMBLY.out.assembly, reads_to_use)

    ALIGN_CHROMOSOMES(POLISH_RACON.out.polished_assembly, DOWNLOAD_S288C_CHROMOSOMES.out.S288C_chromosomes)

    ASSIGN_CHROMOSOME_NAMES(
        file("${projectDir}/bin/plot_dotplot.py"),
        file("${projectDir}/bin/assign_contig_names_to_chromosomes.py"), 
        POLISH_RACON.out.polished_assembly, 
        ALIGN_CHROMOSOMES.out.best_hits_paf,
        ALIGN_CHROMOSOMES.out.all_hits_paf)

    QC_COVERAGE(ASSIGN_CHROMOSOME_NAMES.out.polished_assembly_chr_names, reads_to_use)

    QC_QUAST(ASSIGN_CHROMOSOME_NAMES.out.polished_assembly_chr_names)

    QC_BUSCO(ASSIGN_CHROMOSOME_NAMES.out.polished_assembly_chr_names)

    DOWNLOAD_S288C_CDNA()

    DOWNLOAD_S288C_PROTEINS()

    ANNOTATE_MAKER(ASSIGN_CHROMOSOME_NAMES.out.polished_assembly_chr_names, DOWNLOAD_S288C_CDNA.out.S288C_cDNA, DOWNLOAD_S288C_PROTEINS.out.S288C_proteins)

    MERGE_MAKER_OUTPUT(ANNOTATE_MAKER.out.maker_output_dir)

    CREATE_DIAMOND_DB(DOWNLOAD_S288C_PROTEINS.out.S288C_proteins)

    ANNOTATE_DIAMOND(MERGE_MAKER_OUTPUT.out.proteins, CREATE_DIAMOND_DB.out.swissprot_and_s288c_prot_db)
    
    SEQUENCE_ANNOTATION_PYTHON(
        MERGE_MAKER_OUTPUT.out.filtered_gff, 
        MERGE_MAKER_OUTPUT.out.proteins, 
        MERGE_MAKER_OUTPUT.out.transcripts, 
        ANNOTATE_DIAMOND.out.results, 
        file("${projectDir}/bin/format_final_CDS_and_transcript_seqs.py"))

    COLLECT_FINAL_RESULTS(
        POLISH_RACON.out.polished_assembly,
        MERGE_MAKER_OUTPUT.out.gff,
        MERGE_MAKER_OUTPUT.out.proteins,
        MERGE_MAKER_OUTPUT.out.transcripts,
        QC_BUSCO.out.summary,
        QC_BUSCO.out.full_table,
        QC_QUAST.out.outputs,
        QC_NANOPLOT.out[0],
        QC_COVERAGE.out.sorted_bam,
        QC_COVERAGE.out.per_base_coverage,
        QC_COVERAGE.out.report,
        ANNOTATE_DIAMOND.out.results,
        ANNOTATE_DIAMOND.out.annotated,
        SEQUENCE_ANNOTATION_PYTHON.out.final_proteins,
        SEQUENCE_ANNOTATION_PYTHON.out.final_transcripts,
        QC_BANDAGE.out.png,
        QC_BANDAGE.out.svg,
        ASSIGN_CHROMOSOME_NAMES.out.polished_assembly_chr_names,
        SEQUENCE_ANNOTATION_PYTHON.out.gff_wth_gene_names,
        ASSIGN_CHROMOSOME_NAMES.out.dotplot
    )
    
}