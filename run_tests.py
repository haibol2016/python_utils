#!/usr/bin/env python3
"""
Simple test runner for extract_subseq.py
"""

import subprocess
import sys
import os
import logging

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)

def run_tests():
    """Run the test suite."""
    logging.info("Running tests for extract_subseq.py...")
    logging.info("=" * 50)
    
    # Run the test file
    result = subprocess.run([sys.executable, 'test_extract_subseq.py'], 
                          capture_output=True, text=True)
    
    logging.info("STDOUT:")
    logging.info(result.stdout)
    
    if result.stderr:
        logging.error("STDERR:")
        logging.error(result.stderr)
    
    logging.info(f"Return code: {result.returncode}")
    return result.returncode == 0

def create_test_data():
    """Create test data files."""
    logging.info("\nCreating test data files...")
    
    # Create sample table file
    table_content = """hsa-let-7a-5p\t+\t10|TCCCTG|6\t1\tTGAGGTAGTAGGTTGTATAGTT
hsa-let-7b-5p\t+\t5|TCCCGG|14\t2\tTGAGGTAGTAGGTTGTATAGTT
hsa-let-7c-5p\t-\t15|TCCCAG|8\t3\tTGAGGTAGTAGGTTGTATAGTT"""
    
    with open('test_table.txt', 'w') as f:
        f.write(table_content)
    
    # Create sample FASTA file
    fasta_content = """>10|TCCCTG|6
ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG
>5|TCCCGG|14
GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG
>15|TCCCAG|8
TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"""
    
    with open('test_sequences.fasta', 'w') as f:
        f.write(fasta_content)
    
    logging.info("Created test_table.txt and test_sequences.fasta")

def run_manual_test():
    """Run a manual test of the main script."""
    logging.info("\nRunning manual test...")
    logging.info("=" * 30)
    
    try:
        result = subprocess.run([sys.executable, '001.extract.subseq.py', 
                               'test_table.txt', 'test_sequences.fasta'], 
                              capture_output=True, text=True)
        
        logging.info("Output:")
        logging.info(result.stdout)
        
        if result.stderr:
            logging.error("Errors:")
            logging.error(result.stderr)
            
        return result.returncode == 0
    except Exception as e:
        logging.error(f"Error running manual test: {e}")
        return False

if __name__ == '__main__':
    logging.info("Test Suite for extract_subseq.py")
    logging.info("=" * 40)
    
    # Create test data
    create_test_data()
    
    # Run unit tests
    logging.info("\n1. Running unit tests...")
    test_success = run_tests()
    
    # Run manual test
    logging.info("\n2. Running manual test...")
    manual_success = run_manual_test()
    
    # Summary
    logging.info("\n" + "=" * 40)
    logging.info("TEST SUMMARY:")
    logging.info(f"Unit tests: {'PASSED' if test_success else 'FAILED'}")
    logging.info(f"Manual test: {'PASSED' if manual_success else 'FAILED'}")
    
    if test_success and manual_success:
        logging.info("All tests PASSED! ✅")
    else:
        logging.error("Some tests FAILED! ❌")
        sys.exit(1)
