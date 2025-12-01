process SUBSAMPLE_READS {

    input: 
    path reads
    val subsample

    output:
    path "subsampled_${reads.simpleName}.fastq.gz", emit: reads

    script:   
    """
    seqtk sample -s100 ${reads} ${subsample} | gzip > subsampled_${reads.simpleName}.fastq.gz
    """
}