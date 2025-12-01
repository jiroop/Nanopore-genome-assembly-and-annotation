#! /usr/bin/env nextflow

// Process to assess coverage of reads mapped back to assembly using Minimap2 and Samtools
process QC_COVERAGE {
    publishDir "${params.outdir}/minimap2", mode: 'copy'
    
    input:
    path assembly
    path reads
    
    output:
    path "coverage_report.txt", emit: report
    path "coverage_per_base.txt", emit: per_base_coverage
    path "overlaps.sorted.bam", emit: sorted_bam
    
    script:
    """
    minimap2 -ax map-ont -t ${task.cpus} ${assembly} ${reads} | \
        samtools view -b - | \
        samtools sort - > overlaps.sorted.bam
    
    samtools index overlaps.sorted.bam
    samtools coverage overlaps.sorted.bam > coverage_report.txt
    samtools depth overlaps.sorted.bam > coverage_per_base.txt
    """
}

process ALIGN_CHROMOSOMES {
    publishDir "${params.outdir}/minimap2", mode: 'copy'
    
    input:
    path assembly
    path s288c_genome 
    
    output:
    path "alignment.paf", emit: all_hits_paf
    path "best_hits.paf", emit: best_hits_paf
    
    script:
    """
    # Align contigs to S288C chromosomes
    minimap2 -x asm5 -t ${task.cpus} ${s288c_genome} ${assembly} > alignment.paf
    
    # Parse PAF to assign chromosomes (best hit by alignment length)

    # Create best hits PAF with header
    { echo -e "QueryName\\tQueryLen\\tQueryStart\\tQueryEnd\\tStrand\\tTargetName\\tTargetLen\\tTargetStart\\tTargetEnd\\tMatches\\tAlignLen\\tMapQual"; \\
      sort -k1,1 -k11,11nr alignment.paf | awk '!seen[\$1]++'; } > best_hits.paf
    """
}