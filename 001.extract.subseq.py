#!/usr/bin/env python3
"""
Extract subsequences flanking microRNAs from FASTA sequences.
Based on table data where column 2 == "+", use starting index in column 4 (zero-based index)
and microRNA sequence in column 5 to extract flanking subsequences. Only output subsequences >= 18 bases long.
The sequences are in a fasta file, storing the duplicate-collapsed reads.
The table data is in a tab-separated file, output by Bowtie by aligning mature microRNAs to the duplicate-collapsed reads. 
"""

import sys
import logging
from Bio import SeqIO
from collections import defaultdict

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.StreamHandler(sys.stderr)  # Log to stderr to avoid interfering with output
    ]
)

def parse_table_line(line):
    """Parse a table line and extract relevant information."""
    fields = line.strip().split("\t")
    if len(fields) < 5:
        return None
    # Column 1 (index 0): microRNA ID
    mirna_id = fields[0].split(" ")[0]

    # Column 2 (index 1): strand
    strand = fields[1]
    if strand != "+":
        return None
    
    # Column 3 (index 2): read ID
    read_id = fields[2]
    
    # Column 4 (index 3): start index 
    start_idx = int(fields[3])
    
    # Column 5 (index 4): microRNA sequence
    mirna_seq = fields[4]

    # return a list.
    return [read_id, start_idx, mirna_id, mirna_seq]


def extract_flanking_sequence(sequence, start_idx, mirna_seq):
    """Extract flanking sequence around microRNA."""
    mirna_len = len(mirna_seq)
    end_idx = start_idx + mirna_len
    
    # Extract upstream and downstream sequences 
    upstream_seq = sequence[0:start_idx]
    downstream_seq = sequence[end_idx:]
    return upstream_seq, downstream_seq
    

def main():
    if len(sys.argv) != 3:
        logging.error("Usage: python extract_subseq.py <table_file> <fasta_file>")
        sys.exit(1)
    
    table_file = sys.argv[1]
    fasta_file = sys.argv[2]
    
    logging.info(f"Processing table file: {table_file}")
    logging.info(f"Processing FASTA file: {fasta_file}")
    
    # store the table data in a dictionary
    table_data = defaultdict(dict)
    try:
        with open(table_file, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                data = parse_table_line(line)
                if data is None:
                    continue
                read_id, start_idx, mirna_id, mirna_seq = data
                table_data[read_id]={'start_idx': start_idx, 
                'mirna_id': mirna_id,   
                'mirna_seq': mirna_seq}
    except FileNotFoundError:
        logging.error(f"Table file '{table_file}' not found")
        sys.exit(1)  


    # Process fasta file
    try:
        with open(fasta_file, 'r') as f:
            for record in SeqIO.parse(f, "fasta"):
                read_id = record.id
                sequence = str(record.seq)
                
                if read_id not in table_data:
                    logging.warning(f"Read ID '{read_id}' not found in microRNA table file")
                    continue
                
                start_idx = table_data[read_id]['start_idx']
                mirna_id = table_data[read_id]['mirna_id']
                mirna_seq = table_data[read_id]['mirna_seq']
                
                # Extract flanking sequences
                upstream, downstream = extract_flanking_sequence(sequence, start_idx, mirna_seq)
                
                # Output if sequence is >= 18 bases
                if len(upstream) >= 18:
                    logging.info(f"Extracting upstream sequence for {read_id}_{mirna_id}")
                    print(f">{read_id}_{mirna_id}_upstream_{mirna_seq}")
                    print(upstream)
                
                if len(downstream) >= 18:
                    logging.info(f"Extracting downstream sequence for {read_id}_{mirna_id}")
                    print(f">{read_id}_{mirna_id}_downstream_{mirna_seq}")
                    print(downstream)           
    except FileNotFoundError:
        logging.error(f"Fasta file '{fasta_file}' not found")
        sys.exit(1)

if __name__ == "__main__":
    main()