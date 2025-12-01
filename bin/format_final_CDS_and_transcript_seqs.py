#!/usr/bin/env python3
import re
"""
Script to annotate FASTA sequence files with information from Diamond BLAST results.

This script performs three main tasks:
1. Reads a Diamond BLAST results file and extracts annotation information
2. Updates FASTA headers in a protein file with this annotation data
3. Updates FASTA headers in a transcript file with the same annotation data

Each sequence gets a new header containing: gene name, species, sequence identity,
coverage metrics, E-value, and Swiss-Prot ID.
"""


def Parse_annotations(annotation_file, mapping_output_file):
    """
    Parse Diamond results and create annotation dictionaries.
    Also writes a TSV mapping file for reuse.
    
    Args:
        annotation_file: Path to diamond_results.tsv
        mapping_output_file: Path to write gene_name_mappings.tsv
    
    Returns:
        annotation_dict: Full headers for FASTA files
        gene_name_dict: Simple gene_id -> gene_name mapping for GFF
    """
    annotation_dict = {}
    gene_name_dict = {}
    
    # Open mapping file for writing
    with open(mapping_output_file, "w") as mapping_file:
        # Write header
        mapping_file.write("GeneID\tGeneName\tSpecies\tPercIdentity\tQueryCov\tSubjectCov\tEvalue\tSwissProtID\n")
        
        with open(annotation_file, "r") as f:
            for line in f:
                split_line = line.strip().split("\t")
                label = split_line[0].split("-mRNA-")[0]

                
                if "sp|" in split_line[1]:
                    species = split_line[1].split("|")[2].split("_")[1]
                    gene = split_line[1].split("|")[2].split("_")[0]
                    swissprot_id = split_line[1].split("|")[1]
                else:
                    species = "YEAST"
                    gene = split_line[1]
                    swissprot_id = "NA"
                
                perc_ID = split_line[2]
                perc_query_cov = split_line[12]
                perc_subject_cov = split_line[13]
                evalue = split_line[10]
                
                # Full header for FASTA files
                header = f">gene={gene}|sp={species}|prot_%ID={perc_ID}|prot_Qcov={perc_query_cov}|prot_Scov={perc_subject_cov}|prot_eval={evalue}|SPID={swissprot_id}|{split_line[0]}"
                annotation_dict[label] = header
                
                # Simple mapping for GFF
                gene_name_dict[label] = gene
                
                # Write to mapping file
                mapping_file.write(f"{label}\t{gene}\t{species}\t{perc_ID}\t{perc_query_cov}\t{perc_subject_cov}\t{evalue}\t{swissprot_id}\n")
    
    return annotation_dict, gene_name_dict


def Annotate_fasta_file(input_fasta, output_fasta, annotation_dict, file_type):
    """
    Read a FASTA file and write a new file with updated headers from annotations.
    
    This function processes a FASTA file sequence by sequence:
    1. Reads header lines (starting with ">")
    2. Extracts the sequence ID from the header
    3. Looks up the ID in the annotation dictionary
    4. Writes either the annotated header or the original header
    5. Writes the sequence data
    
    If a sequence ID is not found in the annotation dictionary, it's added with
    the original ID as the header value. This allows us to track which sequences
    were not annotated.
    
    Args:
        input_fasta: Path to input FASTA file to process
        output_fasta: Path to output FASTA file to write
        annotation_dict: Dictionary mapping sequence IDs to annotation headers
                        (will be modified if unannotated sequences are found)
        file_type: String describing the sequence type ("Protein" or "Transcript")
                  Used only for logging/reporting
    """
    # Open output file for writing
    with open(output_fasta, "w") as outfile:
        # Initialize variables to track sequences and annotations
        sequence = ""  # Buffer to accumulate sequence lines
        no_annotation_counter = 0  # Count of sequences without annotations
        annotation_counter = 0  # Count of sequences with annotations
        
        # Open and read the input FASTA file
        with open(input_fasta, "r") as seq_file:
            for line in seq_file:
                # Check if this line is a header line (starts with ">")
                if line.startswith(">"):
                    # If we have a previous sequence buffered, write it now
                    # (We wait until the next header to write so we can check
                    # the ID against the annotation dictionary)
                    if sequence != "" and seq_id in annotation_dict:
                        # Write the annotation header and the sequence
                        outfile.write(annotation_dict[seq_id] + "\n")
                        outfile.write(sequence)
                        sequence = ""  # Reset sequence buffer
                    
                    # Extract the sequence ID from the header
                    # Remove the ">" at the beginning and take only the first word
                    seq_id = line.strip().split("-mRNA-")[0][1:]
                    
                    # Check if this sequence ID has an annotation
                    if seq_id not in annotation_dict:
                        # No annotation found
                        no_annotation_counter += 1
                        # Add it to the dictionary with the original ID as value
                        # This marks it as "unannotated" for this file type
                        annotation_dict[seq_id] = seq_id
                    else:
                        # Annotation found
                        annotation_counter += 1
                
                else:
                    # This is a sequence line, not a header
                    # Append it to the buffer (we'll write it when we hit the next header)
                    sequence += line
    
    # Print statistics for this file
    print(f"{file_type} sequences with Diamond annotations: {annotation_counter}")
    print(f"{file_type} sequences with no Diamond annotation: {no_annotation_counter}")



def Add_gene_names_to_gff(gff_file, gene_name_dict, output_gff):
    """
    Update GFF file with gene names from the gene_name_dict.
    Updates Name= attribute for gene, mRNA, and CDS features.
    """
    with open(output_gff, "w") as out_gff:
        with open(gff_file, "r") as in_gff:
            for line in in_gff:
                # Pass through comment lines
                if line.startswith("#"):
                    out_gff.write(line)
                    continue
                
                split_line = line.strip().split("\t")
                if len(split_line) < 9:
                    out_gff.write(line)
                    continue
                
                attributes = split_line[8]
                
                # Extract gene ID from the ID attribute
                gene_id = None
                for attr in attributes.split(";"):
                    if attr.startswith("ID="):
                        id_value = attr[3:]
                        if "-mRNA-" in id_value:
                            # for mRNA and CDS features
                            gene_id = id_value.split("-mRNA-")[0]
                        else:
                            # for gene features
                            gene_id = id_value
                        break
                
                # Look up gene name and update attributes
                if gene_id and gene_id in gene_name_dict:
                    gene_name = gene_name_dict[gene_id]
                    
                    # Keep all attributes except Name, then add new Name
                    new_attrs = [attr for attr in attributes.split(";") if not attr.startswith("Name=")]
                    new_attrs.append(f"Name={gene_name}")
                    
                    split_line[8] = ";".join(new_attrs)
                    out_gff.write("\t".join(split_line) + "\n")
                else:
                    # No annotation found, write as-is
                    out_gff.write(line)
    
    print(f"GFF file annotated and written to {output_gff}")




def main():
    """
    Main entry point for the script.
    
    Orchestrates the workflow:
    1. Parse Diamond results into an annotation dictionary
    2. Make two independent copies (one for proteins, one for transcripts)
    3. Process protein FASTA file with first copy
    4. Process transcript FASTA file with second copy
    
    We use separate copies so that unannotated sequences discovered during
    protein processing don't affect the transcript processing, keeping
    the annotations independent for each file type.
    """
    
    # STEP 1: Parse the Diamond BLAST results file
    annotation_dict, gene_name_dict = Parse_annotations("diamond_results.tsv", "maker_label_to_gene_name_mapping.tsv")
    
    # STEP 2: Make two independent copies of the annotation dictionary
    protein_annotation_dict = annotation_dict.copy()
    transcript_annotation_dict = annotation_dict.copy()
    
    # STEP 3: Process protein sequences
    Annotate_fasta_file(
        "maker_output.all.maker.proteins.fasta",
        "final_annotated_proteins.fasta",
        protein_annotation_dict,
        "Protein"
    )
    print()  # Blank line for readability
    
    # STEP 4: Process transcript sequences
    Annotate_fasta_file(
        "maker_output.all.maker.transcripts.fasta",
        "final_annotated_transcripts.fasta",
        transcript_annotation_dict,
        "Transcript"
    )

    # STEP 5: Add gene names to GFF file
    Add_gene_names_to_gff(
        "maker_annotations_filtered.gff3",
        gene_name_dict,
        "gff_with_gene_names.gff3"
    )
    

if __name__ == "__main__":
    main()