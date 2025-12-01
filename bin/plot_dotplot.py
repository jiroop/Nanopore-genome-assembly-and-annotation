#!/usr/bin/env python3
"""
PAF Dotplot Generator
Creates a dotplot visualization from a PAF (Pairwise mApping Format) alignment file.
Useful for visualizing genomic alignments, such as yeast genome comparisons.
"""
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import sys
from collections import defaultdict

# ===== CONFIGURATION =====
PAF_FILE = 'alignment.paf'  # Change this to your PAF file name
OUTPUT_FILE = 'dotplot.png'
MIN_MAPQ = 5 # Minimum alignment quality
FIGSIZE = (12, 12)
DPI = 300
# =========================

def parse_paf(paf_file):
    """
    Parse a PAF file and extract alignment coordinates.
    
    PAF format columns:
    0: Query sequence name
    1: Query sequence length
    2: Query start (0-based)
    3: Query end
    4: Strand (+ or -)
    5: Target sequence name
    6: Target sequence length
    7: Target start (0-based)
    8: Target end
    9: Number of residue matches
    10: Alignment block length
    11: Mapping quality
    """
    # Initialize lists and dictionaries to store parsed data
    alignments = []          # Will store all alignment information
    query_lengths = {}       # Will store the length of each query sequence
    target_lengths = {}      # Will store the length of each target sequence
    
    try:
        # Open and read the PAF file line by line
        with open(paf_file, 'r') as f:
            for line in f:
                # Skip comment lines
                if line.startswith('#'):
                    continue
                
                # Split the line into tab-separated fields
                fields = line.strip().split('\t')
                
                # Skip lines that don't have enough fields
                if len(fields) < 12:
                    continue
                
                # Extract the relevant fields from the PAF format
                query_name = fields[0]              # Name of query sequence (e.g., chromosome)
                query_len = int(fields[1])          # Total length of query sequence
                query_start = int(fields[2])        # Start position in query (0-based)
                query_end = int(fields[3])          # End position in query
                strand = fields[4]                  # Strand: '+' for forward, '-' for reverse
                target_name = fields[5]             # Name of target sequence
                target_len = int(fields[6])         # Total length of target sequence
                target_start = int(fields[7])       # Start position in target (0-based)
                target_end = int(fields[8])         # End position in target
                mapping_quality = int(fields[11])   # Mapping quality score
                
                # Store the full length of each sequence (handles multiple chromosomes)
                query_lengths[query_name] = query_len
                target_lengths[target_name] = target_len
                
                # Store this alignment's information as a dictionary
                alignments.append({
                    'query_name': query_name,
                    'query_start': query_start,
                    'query_end': query_end,
                    'target_name': target_name,
                    'target_start': target_start,
                    'target_end': target_end,
                    'strand': strand,
                    'mapq': mapping_quality
                })
                
    except FileNotFoundError:
        print(f"Error: File '{paf_file}' not found.")
        sys.exit(1)
    
    return alignments, query_lengths, target_lengths

def determine_sequence_order(alignments, query_lengths, target_lengths, min_mapq):
    """
    Determine the optimal ordering of query and target sequences
    so that aligned sequences appear in the same cumulative order.
    This makes perfect alignments appear as diagonal lines.
    """
    # Filter alignments by quality
    filtered_alignments = [a for a in alignments if a['mapq'] >= min_mapq]
    
    # Build alignment relationship: query -> target with total alignment length
    query_to_target = defaultdict(lambda: defaultdict(int))
    
    for aln in filtered_alignments:
        alignment_length = aln['query_end'] - aln['query_start']
        query_to_target[aln['query_name']][aln['target_name']] += alignment_length
    
    # For each query, find its primary target (most aligned bases)
    query_primary_target = {}
    for query_name in query_lengths.keys():
        if query_name in query_to_target and query_to_target[query_name]:
            primary_target = max(query_to_target[query_name].items(), 
                               key=lambda x: x[1])[0]
            query_primary_target[query_name] = primary_target
    
    # Build target to query mapping
    target_to_query = defaultdict(lambda: defaultdict(int))
    for aln in filtered_alignments:
        alignment_length = aln['query_end'] - aln['query_start']
        target_to_query[aln['target_name']][aln['query_name']] += alignment_length
    
    # Determine target order (use natural sort or explicit order if available)
    target_order = sorted(target_lengths.keys())
    
    # Order queries to match target order based on alignments
    query_order = []
    used_queries = set()
    
    # First pass: add queries in order of their primary target
    for target in target_order:
        # Find all queries that primarily align to this target
        matching_queries = [q for q, t in query_primary_target.items() 
                          if t == target and q not in used_queries]
        # Sort by alignment strength to this target
        matching_queries.sort(key=lambda q: query_to_target[q][target], reverse=True)
        query_order.extend(matching_queries)
        used_queries.update(matching_queries)
    
    # Second pass: add any remaining queries
    remaining_queries = [q for q in sorted(query_lengths.keys()) 
                        if q not in used_queries]
    query_order.extend(remaining_queries)
    
    return query_order, target_order

def create_dotplot(alignments, query_lengths, target_lengths, 
                   output_file, min_mapq, figsize, dpi):
    """
    Create a dotplot from PAF alignments with ordered sequences.
    """
    
    # === VALIDATION ===
    # Check if we have any alignments to plot
    if not alignments:
        print("Error: No alignments found in PAF file.")
        sys.exit(1)
    
    # Filter alignments by mapping quality threshold
    filtered_alignments = [a for a in alignments if a['mapq'] >= min_mapq]
    
    if not filtered_alignments:
        print(f"Error: No alignments with MAPQ >= {min_mapq}")
        sys.exit(1)
    
    print(f"Plotting {len(filtered_alignments)} alignments (MAPQ >= {min_mapq})")
    
    # === DETERMINE OPTIMAL SEQUENCE ORDER ===
    query_order, target_order = determine_sequence_order(
        alignments, query_lengths, target_lengths, min_mapq
    )
    
    print(f"Query order: {query_order}")
    print(f"Target order: {target_order}")
    
    # === CREATE CUMULATIVE COORDINATE SYSTEM ===
    # When plotting multiple chromosomes, we need to place them end-to-end
    # These dictionaries will store where each chromosome starts in the plot
    query_offsets = {}
    target_offsets = {}
    
    # Calculate cumulative positions for query sequences in determined order
    cumulative_query = 0
    for qname in query_order:
        query_offsets[qname] = cumulative_query  # This chromosome starts here
        cumulative_query += query_lengths[qname]  # Next chromosome starts after this one
    
    # Calculate cumulative positions for target sequences in determined order
    cumulative_target = 0
    for tname in target_order:
        target_offsets[tname] = cumulative_target
        cumulative_target += target_lengths[tname]
    
    # === CREATE THE PLOT ===
    fig, ax = plt.subplots(figsize=figsize)
    
    # === PLOT EACH ALIGNMENT ===
    # Loop through all alignments and draw them as lines
    for aln in filtered_alignments:
        # Get the offset for this chromosome
        query_offset = query_offsets[aln['query_name']]
        target_offset = target_offsets[aln['target_name']]
        
        # Calculate actual coordinates in the cumulative system
        x1 = target_offset + aln['target_start']  # Start on target (x-axis)
        x2 = target_offset + aln['target_end']    # End on target
        y1 = query_offset + aln['query_start']    # Start on query (y-axis)
        y2 = query_offset + aln['query_end']      # End on query
        
        # Choose color based on strand orientation
        # Blue = forward strand (+), Red = reverse strand (-)
        color = 'blue' if aln['strand'] == '+' else 'red'
        alpha = 1  # Transparency level
        
        # Draw a line representing this alignment
        ax.plot([x1, x2], [y1, y2], color=color, alpha=alpha, linewidth=2.5)
    
    # === ADD CHROMOSOME BOUNDARIES ===
    # If we have multiple query sequences, draw horizontal lines between them
    if len(query_lengths) > 1:
        for offset in query_offsets.values():
            if offset > 0:  # Don't draw a line at position 0
                ax.axhline(y=offset, color='gray', linestyle='--', 
                          linewidth=0.5, alpha=0.75)
    
    # If we have multiple target sequences, draw vertical lines between them
    if len(target_lengths) > 1:
        for offset in target_offsets.values():
            if offset > 0:
                ax.axvline(x=offset, color='gray', linestyle='--', 
                          linewidth=0.5, alpha=0.75)
    
    # Set limits from 0 to total length of the query and target sequences
    ax.set_xlim(0, cumulative_target)
    ax.set_ylim(0, cumulative_query)
    
    # === ADD LABELS AND FORMATTING ===
    ax.set_xlabel('Target Position (bp)', fontsize=12)
    ax.set_ylabel('Query Position (bp)', fontsize=12)
    ax.set_title('PAF Alignment Dotplot (Ordered)', fontsize=14, fontweight='bold')
    
    # === ADD CHROMOSOME/CONTIG LABELS ===
    # Create tick marks at the center of each chromosome/contig
    
    # Target (x-axis) labels
    target_tick_positions = []
    target_tick_labels = []
    for tname in target_order:
        offset = target_offsets[tname]
        length = target_lengths[tname]
        center = offset + length / 2  # Center of this chromosome
        target_tick_positions.append(center)
        target_tick_labels.append(tname)
    
    # Query (y-axis) labels
    query_tick_positions = []
    query_tick_labels = []
    for qname in query_order:
        offset = query_offsets[qname]
        length = query_lengths[qname]
        center = offset + length / 2  # Center of this chromosome
        query_tick_positions.append(center)
        query_tick_labels.append(qname)
    
    # Set the tick positions and labels
    ax.set_xticks(target_tick_positions)
    ax.set_xticklabels(target_tick_labels, rotation=45, ha='right')
    ax.set_yticks(query_tick_positions)
    ax.set_yticklabels(query_tick_labels)
    
    # Add a legend to show what the colors mean
    forward_patch = mpatches.Patch(color='blue', alpha=0.75, label='Forward (+)')
    reverse_patch = mpatches.Patch(color='red', alpha=0.75, label='Reverse (-)')
    ax.legend(handles=[forward_patch, reverse_patch], loc='upper left')
    
    # Set equal aspect ratio so the plot is square (true dotplot)
    ax.set_aspect('equal', adjustable='box')
    
    # === SAVE THE FIGURE ===
    plt.tight_layout()
    plt.savefig(output_file, dpi=dpi, bbox_inches='tight')
    print(f"Dotplot saved to: {output_file}")
    
    # === PRINT STATISTICS ===
    print(f"\nStatistics:")
    print(f"  Total query length: {cumulative_query:,} bp")
    print(f"  Total target length: {cumulative_target:,} bp")
    print(f"  Number of query sequences: {len(query_lengths)}")
    print(f"  Number of target sequences: {len(target_lengths)}")
    print(f"  Forward alignments: {sum(1 for a in filtered_alignments if a['strand'] == '+')}")
    print(f"  Reverse alignments: {sum(1 for a in filtered_alignments if a['strand'] == '-')}")

def main():
    # Step 1: Read and parse the PAF file
    print(f"Reading PAF file: {PAF_FILE}")
    alignments, query_lengths, target_lengths = parse_paf(PAF_FILE)
    
    # Step 2: Create and save the dotplot
    create_dotplot(
        alignments, 
        query_lengths, 
        target_lengths,
        output_file=OUTPUT_FILE,
        min_mapq=MIN_MAPQ,
        figsize=FIGSIZE,
        dpi=DPI
    )

# This block runs when the script is executed directly
if __name__ == '__main__':
    main()