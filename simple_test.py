#!/usr/bin/env python3
"""
Simple test for extract_subseq.py - can be run directly
"""

import sys
import os
import logging

# Configure logging for tests
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)

# Add current directory to path to import the module
sys.path.insert(0, '.')

def test_parse_table_line():
    """Test the parse_table_line function."""
    logging.info("Testing parse_table_line...")
    
    # Import the function
    try:
        # Import from the actual script file
        import importlib.util
        spec = importlib.util.spec_from_file_location("extract_subseq", "001.extract.subseq.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        parse_table_line = module.parse_table_line
    except Exception as e:
        logging.error(f"Error importing parse_table_line: {e}")
        return False
    
    # Test cases (using tab-separated format as expected by the script)
    # Format: mirna_id, strand, read_id, start_idx, mirna_seq, other_fields...
    test_cases = [
        # Valid positive strand
        ("hsa-let-7a-5p\t+\t2846021|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT\tother", 
         ['2846021|TCCCTG|6',1, "hsa-let-7a-5p", "TGAGGTAGTAGGTTGTATAGTT"]),
        # Negative strand (should return None)
        ("hsa-let-7a-5p\t-\t2846021|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT\tother", 
         None),
        # Insufficient fields
        ("hsa-let-7a-5p\t+", None),
    ]
    
    for i, (input_line, expected) in enumerate(test_cases):
        result = parse_table_line(input_line)
        if result == expected:
            logging.info(f"  Test {i+1}: PASSED")
        else:
            logging.error(f"  Test {i+1}: FAILED - Expected {expected}, got {result}")
            return False
    
    logging.info("parse_table_line tests: PASSED")
    return True

def test_extract_flanking_sequence():
    """Test the extract_flanking_sequence function."""
    logging.info("Testing extract_flanking_sequence...")
    
    try:
        # Import from the actual script file
        import importlib.util
        spec = importlib.util.spec_from_file_location("extract_subseq", "001.extract.subseq.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        extract_flanking_sequence = module.extract_flanking_sequence
    except Exception as e:
        logging.error(f"Error importing extract_flanking_sequence: {e}")
        return False
    
    # Test case
    sequence = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
    start_idx = 10
    mirna_seq = "ATCG"
    
    upstream, downstream = extract_flanking_sequence(sequence, start_idx, mirna_seq)
    
    expected_upstream = "ATCGATCGAT"
    expected_downstream = "CGATCGATCGATCGATCGATCGATCG"
    
    if upstream == expected_upstream and downstream == expected_downstream:
        logging.info("  extract_flanking_sequence test: PASSED")
        return True
    else:
        logging.error("  extract_flanking_sequence test: FAILED")
        logging.error(f"    Expected upstream: {expected_upstream}, got: {upstream}")
        logging.error(f"    Expected downstream: {expected_downstream}, got: {downstream}")
        return False

def test_full_pipeline():
    """Test the full pipeline with sample data."""
    logging.info("Testing full pipeline...")
    
    # Create temporary test files (using tab-separated format)
    # Format: mirna_id, strand, read_id, start_idx, mirna_seq, other_fields...
    table_content = """hsa-let-7a-5p\t+\t10|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT\tother
hsa-let-7b-5p\t+\t5|TCCCGG|14\t2\tTGAGGTAGTAGGTTGTATAGTT\tother"""
    
    fasta_content = """>110|TCCCTG|6
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
>5|TCCCGG|14
GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"""
    
    # Write test files
    with open('test_table.txt', 'w') as f:
        f.write(table_content)
    
    with open('test_sequences.fasta', 'w') as f:
        f.write(fasta_content)
    
    # Run the script
    try:
        import subprocess
        result = subprocess.run([sys.executable, '001.extract.subseq.py', 
                               'test_table.txt', 'test_sequences.fasta'], 
                              capture_output=True, text=True)
        
        if result.returncode == 0:
            logging.info("  Full pipeline test: PASSED")
            logging.info("  Output preview:")
            logging.info("  " + result.stdout[:200] + "..." if len(result.stdout) > 200 else "  " + result.stdout)
            return True
        else:
            logging.error("  Full pipeline test: FAILED")
            logging.error(f"  Error: {result.stderr}")
            return False
    except Exception as e:
        logging.error(f"  Full pipeline test: FAILED - {e}")
        return False
    finally:
        # Clean up test files
        for f in ['test_table.txt', 'test_sequences.fasta']:
            if os.path.exists(f):
                os.remove(f)

def main():
    """Run all tests."""
    logging.info("Simple Test Suite for extract_subseq.py")
    logging.info("=" * 45)
    
    tests = [
        test_parse_table_line,
        test_extract_flanking_sequence,
        test_full_pipeline
    ]
    
    passed = 0
    total = len(tests)
    
    for test in tests:
        if test():
            passed += 1
        print()
    
    logging.info("=" * 45)
    logging.info(f"Test Results: {passed}/{total} tests passed")
    
    if passed == total:
        logging.info("All tests PASSED! ✅")
        return 0
    else:
        logging.error("Some tests FAILED! ❌")
        return 1

if __name__ == '__main__':
    sys.exit(main())
