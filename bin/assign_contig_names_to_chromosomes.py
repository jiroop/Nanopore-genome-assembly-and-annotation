#!/usr/bin/env python3

assignment_dict = {}
with open("best_hits.paf") as f:
	for line in f:
		linesplit = line.strip().split("\t")
		if "QueryName" not in linesplit[0]:
			contig = linesplit[0]
			align_len = linesplit[10]
			chromosome_name = linesplit[5]
			assignment_dict[contig] = f"{chromosome_name}_AlignLen:{align_len}"

for key in assignment_dict:
	print (key, assignment_dict[key])


# Write renamed fasta file
with open("polished_assembly_chr_names.fasta", "w") as wf:  
    with open("./polished_assembly.fasta") as f:
        for line in f:
            if line.startswith(">"):
                contig = line[1:].strip().split(" ")[0] 
                if contig in assignment_dict:  # Check if contig exists
                    wf.write(f">{assignment_dict[contig]}\n")  # Write proper header
                else:
                    wf.write(line)  # Keep original if not found
            else:
                wf.write(line)  # Write sequence lines as-is
