#!/usr/bin/env python3
"""
Test suite for 001.extract.subseq.py
"""

import unittest
import tempfile
import os
import sys
from io import StringIO
from unittest.mock import patch

# Import the functions to test
import importlib.util
spec = importlib.util.spec_from_file_location("extract_subseq", "001.extract.subseq.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
parse_table_line = module.parse_table_line
extract_flanking_sequence = module.extract_flanking_sequence

class TestParseTableLine(unittest.TestCase):
    """Test parse_table_line function."""
    
    def test_valid_positive_strand(self):
        """Test parsing a valid line with + strand."""
        line = "hsa-let-7a-5p\t+\t2846021|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT\tother"
        result = parse_table_line(line)
        expected = ["2846021|TCCCTG|6", 1, "hsa-let-7a-5p", "TGAGGTAGTAGGTTGTATAGTT"]
        self.assertEqual(result, expected)
    
    def test_negative_strand_returns_none(self):
        """Test that negative strand returns None."""
        line = "hsa-let-7a-5p\t-\t2846021|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT\tother"
        result = parse_table_line(line)
        self.assertIsNone(result)
    
    def test_insufficient_fields_returns_none(self):
        """Test that lines with insufficient fields return None."""
        line = "hsa-let-7a-5p\t+"
        result = parse_table_line(line)
        self.assertIsNone(result)
    
    def test_empty_line_returns_none(self):
        """Test that empty lines return None."""
        result = parse_table_line("")
        self.assertIsNone(result)

class TestExtractFlankingSequence(unittest.TestCase):
    """Test extract_flanking_sequence function."""
    
    def test_normal_extraction(self):
        """Test normal flanking sequence extraction."""
        sequence = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
        start_idx = 10
        mirna_seq = "ATCG"
        upstream, downstream = extract_flanking_sequence(sequence, start_idx, mirna_seq)
        
        self.assertEqual(upstream, "ATCGATCGAT")
        self.assertEqual(downstream, "ATCGATCGATCGATCGATCGATCG")
    
    def test_start_at_beginning(self):
        """Test when microRNA starts at beginning of sequence."""
        sequence = "ATCGATCGATCGATCG"
        start_idx = 0
        mirna_seq = "ATCG"
        upstream, downstream = extract_flanking_sequence(sequence, start_idx, mirna_seq)
        
        self.assertEqual(upstream, "")
        self.assertEqual(downstream, "ATCGATCG")
    
    def test_end_at_sequence_end(self):
        """Test when microRNA ends at end of sequence."""
        sequence = "ATCGATCGATCGATCG"
        start_idx = 8
        mirna_seq = "ATCG"
        upstream, downstream = extract_flanking_sequence(sequence, start_idx, mirna_seq)
        
        self.assertEqual(upstream, "ATCGATCG")
        self.assertEqual(downstream, "")

class TestIntegration(unittest.TestCase):
    """Integration tests with sample data files."""
    
    def setUp(self):
        """Create temporary test files."""
        # Create sample table data
        self.table_content = """hsa-let-7a-5p\t+\t10|TCCCTG|6\tTGAGGTAGTAGGTTGTATAGTT\t1\tother
hsa-let-7b-5p\t+\t5|TCCCGG|14\tTGAGGTAGTAGGTTGTATAGTT\t2\tother
hsa-let-7c-5p\t-\t15|TCCCAG|8\tTGAGGTAGTAGGTTGTATAGTT\t3\tother"""
        
        # Create sample FASTA data
        self.fasta_content = """>110|TCCCTG|6
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
>5|TCCCGG|14
GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG
>15|TCCCAG|8
TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"""
        
        # Create temporary files
        self.table_file = tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.txt')
        self.fasta_file = tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.fasta')
        
        self.table_file.write(self.table_content)
        self.table_file.close()
        
        self.fasta_file.write(self.fasta_content)
        self.fasta_file.close()
    
    def tearDown(self):
        """Clean up temporary files."""
        os.unlink(self.table_file.name)
        os.unlink(self.fasta_file.name)
    
    def test_full_pipeline(self):
        """Test the complete pipeline with sample data."""
        # Mock sys.argv to provide test file paths
        with patch('sys.argv', ['extract_subseq.py', self.table_file.name, self.fasta_file.name]):
            with patch('sys.stdout', new_callable=StringIO) as mock_stdout:
                # Import and run main function
                from extract_subseq import main
                main()
                
                output = mock_stdout.getvalue()
                
                # Check that output contains expected sequences
                self.assertIn(">10|TCCCTG|6_hsa-let-7a-5p_upstream_TGAGGTAGTAGGTTGTATAGTT", output)
                self.assertIn(">5|TCCCGG|14_hsa-let-7b-5p_upstream_TGAGGTAGTAGGTTGTATAGTT", output)
                self.assertIn(">15|TCCCAG|8_hsa-let-7c-5p_upstream_TGAGGTAGTAGGTTGTATAGTT", output)
                self.assertIn("ATCGATCGAT", output)  # upstream sequence for read 1
                self.assertIn("GGGGGGGGGG", output)  # upstream sequence for read 2

def create_sample_data():
    """Create sample data files for manual testing."""
    # Create sample table file
    with open('sample_table.txt', 'w') as f:
        f.write("""hsa-let-7a-5p\t+\t10|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT
hsa-let-7b-5p\t+\t5|TCCCGG|14\t2\tTGAGGTAGTAGGTTGTATAGTT
hsa-let-7c-5p\t-\t15|TCCCAG|8\t3\tTGAGGTAGTAGGTTGTATAGTT""")
    
    # Create sample FASTA file
    with open('sample_sequences.fasta', 'w') as f:
        f.write(""">110|TCCCTG|6
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
>5|TCCCGG|14
GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG
>15|TCCCAG|8
TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT""")
    
    print("Sample data files created:")
    print("- sample_table.txt")
    print("- sample_sequences.fasta")
    print("\nTo test manually, run:")
    print("python 001.extract.subseq.py sample_table.txt sample_sequences.fasta")

if __name__ == '__main__':
    # Run unit tests
    unittest.main(argv=[''], exit=False, verbosity=2)
    
    # Create sample data files
    create_sample_data()
