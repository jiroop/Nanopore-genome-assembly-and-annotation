#!/usr/bin/env nextflow

// Download S288C reference cDNA sequences from SGD

process DOWNLOAD_S288C_CDNA {

    storeDir "${params.shared_outdir}/reference"

    output:
    path "s288c_cDNA.fasta", emit: S288C_cDNA

    script:
    """
    wget -O s288c_cDNA.fasta.gz \
        https://downloads.yeastgenome.org/sequence/S288C_reference/orf_dna/orf_coding_all.fasta.gz
    
    gunzip s288c_cDNA.fasta.gz
    
    # Quick stats
    echo "S288C cDNA sequences downloaded:"
    grep -c "^>" s288c_cDNA.fasta
    """
}

process DOWNLOAD_S288C_PROTEINS {

    storeDir "${params.shared_outdir}/reference"

    output:
    path "s288c_proteins.fasta", emit: S288C_proteins

    script:
    """
    wget -O s288c_proteins.fasta.gz \
        https://downloads.yeastgenome.org/sequence/S288C_reference/orf_protein/orf_trans_all.fasta.gz
    
    gunzip s288c_proteins.fasta.gz
    
    # Quick stats
    echo "S288C protein sequences downloaded:"
    grep -c "^>" s288c_proteins.fasta
    """
}


process DOWNLOAD_S288C_CHROMOSOMES {

    storeDir "${params.shared_outdir}/reference"

    output:
    path "S288C_R64-5-1_20240529_chromosomes_renamed.fsa", emit: S288C_chromosomes

    script:
    """
    wget -O S288C_reference_genome_R64-5-1_20240529.tgz \
        http://sgd-archive.yeastgenome.org/sequence/S288C_reference/genome_releases/S288C_reference_genome_R64-5-1_20240529.tgz

    
    tar -xzf S288C_reference_genome_R64-5-1_20240529.tgz
    mv ./S288C_reference_genome_R64-5-1_20240529/S288C_reference_sequence_R64-5-1_20240529.fsa.gz S288C_reference_sequence_R64-5-1_20240529.fsa.gz
    gunzip S288C_reference_sequence_R64-5-1_20240529.fsa.gz
    # Rename headers to just chromosome names
    cat S288C_reference_sequence_R64-5-1_20240529.fsa | sed 's/.*chromosome=\\(.*\\)\\]/>chr\\1/' | sed 's/>ref.*location=\\(.*\\)\\] .*/>chr_mito/' > S288C_R64-5-1_20240529_chromosomes_renamed.fsa

    
    # Quick stats
    echo "S288C chromsomes sequences downloaded:"
    grep -c "^>" S288C_R64-5-1_20240529_chromosomes_renamed.fsa

    # Cleanup
    rm -rf S288C_reference_genome_R64-5-1_20240529.tgz S288C_reference_genome_R64-5-1_20240529/

    """
}