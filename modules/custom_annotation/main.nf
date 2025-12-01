
process SEQUENCE_ANNOTATION_PYTHON {

    publishDir "${params.outdir}/custom_annotation", mode: 'copy'

    input:
    path input_gff
    path proteins
    path transcripts
    path diamond_results
    path script
     
    output:
    path "final_annotated_proteins.fasta", emit: final_proteins
    path "final_annotated_transcripts.fasta", emit: final_transcripts
    path "maker_label_to_gene_name_mapping.tsv", emit: gene_name_mapping
    path "gff_with_gene_names.gff3", emit: gff_wth_gene_names

    script:
    """
    python3 ${script}
    """

}

process ASSIGN_CHROMOSOME_NAMES {

    publishDir "${params.outdir}/assembly", mode: 'copy'

    input:
    path dotplot_script
    path name_assignment_script
    path assembly
    path best_hits_paf
    path all_hits_paf

    output:
    path "polished_assembly_chr_names.fasta", emit: polished_assembly_chr_names
    path "dotplot.png", emit: dotplot

    script:
    """
    python3 ${name_assignment_script}
    python3 ${dotplot_script}

    """
}
