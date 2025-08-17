#!/usr/bin/env python3
"""
Test Suite for Data Download Components
Tests for GeneLab data fetching, validation, and preprocessing
"""

import os
import sys
import unittest
import tempfile
import shutil
from pathlib import Path
from unittest.mock import patch, MagicMock
import pandas as pd
import json

# Add project root to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from scripts.python.fetch_genelab import GenelabFetcher


class TestGenelabFetcher(unittest.TestCase):
    """Test cases for GeneLab data fetcher"""
    
    def setUp(self):
        """Set up test environment"""
        self.test_dir = tempfile.mkdtemp()
        self.config = {
            'genelab_accession': 'GLDS-608',
            'osd_accession': 'OSD-635',
            'paths': {'raw_data': os.path.join(self.test_dir, 'test_data')}
        }
        self.fetcher = GenelabFetcher()
        self.fetcher.config = self.config
        
    def tearDown(self):
        """Clean up test environment"""
        shutil.rmtree(self.test_dir)
    
    def test_fetcher_initialization(self):
        """Test fetcher initialization"""
        self.assertIsNotNone(self.fetcher.logger)
        self.assertIsNotNone(self.fetcher.session)
        self.assertEqual(self.fetcher.config['genelab_accession'], 'GLDS-608')
    
    def test_config_loading(self):
        """Test configuration loading"""
        # Test with non-existent config file
        fetcher = GenelabFetcher('nonexistent.yaml')
        self.assertIsNotNone(fetcher.config)
        self.assertIn('genelab_accession', fetcher.config)
    
    def test_metadata_generation(self):
        """Test mock metadata generation"""
        metadata = self.fetcher._generate_mock_metadata('GLDS-608')
        
        self.assertEqual(metadata['accession'], 'GLDS-608')
        self.assertIn('samples', metadata)
        self.assertIn('study_info', metadata)
        
        # Check sample structure
        samples = metadata['samples']
        self.assertGreater(len(samples), 0)
        
        for sample in samples:
            self.assertIn('sample_id', sample)
            self.assertIn('condition', sample)
            self.assertIn('files', sample)
    
    def test_download_url_generation(self):
        """Test download URL generation"""
        metadata = self.fetcher._generate_mock_metadata('GLDS-608')
        download_files = self.fetcher.resolve_download_urls(metadata)
        
        self.assertGreater(len(download_files), 0)
        
        for file_info in download_files:
            self.assertIn('url', file_info)
            self.assertIn('filename', file_info)
            self.assertIn('sample_id', file_info)
            self.assertIn('read_pair', file_info)
    
    def test_sample_id_extraction(self):
        """Test sample ID extraction from filenames"""
        test_cases = [
            ('GLDS608_Flight_01_1.fastq.gz', 'GLDS608_Flight_01'),
            ('sample_R1.fastq.gz', 'sample'),
            ('test_2.fq.gz', 'test'),
        ]
        
        for filename, expected_id in test_cases:
            extracted_id = self.fetcher._extract_sample_id(filename)
            self.assertEqual(extracted_id, expected_id)
    
    def test_read_pair_extraction(self):
        """Test read pair extraction from filenames"""
        test_cases = [
            ('sample_1.fastq.gz', 1),
            ('sample_2.fastq.gz', 2),
            ('sample_R1.fq.gz', 1),
            ('sample_R2.fq.gz', 2),
            ('sample.fastq.gz', 1),  # Default to R1
        ]
        
        for filename, expected_pair in test_cases:
            extracted_pair = self.fetcher._extract_read_pair(filename)
            self.assertEqual(extracted_pair, expected_pair)
    
    def test_mock_file_creation(self):
        """Test creation of mock FASTQ files"""
        output_path = Path(self.test_dir) / "test_file.fastq.gz"
        file_info = {
            'sample_id': 'TEST_001',
            'read_pair': 1,
            'filename': 'test_file.fastq.gz'
        }
        
        success = self.fetcher._create_mock_file(output_path, file_info)
        
        self.assertTrue(success)
        self.assertTrue(output_path.exists())
        
        # Check file content
        import gzip
        with gzip.open(output_path, 'rt') as f:
            content = f.read()
            self.assertIn('@TEST_001.1.1', content)  # First read header
            self.assertIn('AAAAAAAAAA', content)     # Sequence content
            self.assertIn('IIIIIIIIII', content)     # Quality scores
    
    def test_manifest_creation(self):
        """Test manifest file creation"""
        download_results = [
            {
                'filename': 'sample1_1.fastq.gz',
                'sample_id': 'sample1',
                'read_pair': 1,
                'success': True,
                'url': 'http://example.com/sample1_1.fastq.gz'
            },
            {
                'filename': 'sample1_2.fastq.gz',
                'sample_id': 'sample1',
                'read_pair': 2,
                'success': True,
                'url': 'http://example.com/sample1_2.fastq.gz'
            }
        ]
        
        manifest_path = os.path.join(self.test_dir, 'manifest.csv')
        self.fetcher.create_manifest(download_results, manifest_path)
        
        self.assertTrue(os.path.exists(manifest_path))
        
        # Check manifest content
        manifest_df = pd.read_csv(manifest_path)
        self.assertEqual(len(manifest_df), 2)
        self.assertIn('filename', manifest_df.columns)
        self.assertIn('sample_id', manifest_df.columns)
        self.assertIn('read_pair', manifest_df.columns)
        self.assertIn('status', manifest_df.columns)
    
    def test_units_file_creation(self):
        """Test units.tsv file creation"""
        download_results = [
            {
                'filename': 'GLDS608_Flight_01_1.fastq.gz',
                'sample_id': 'GLDS608_Flight_01',
                'read_pair': 1,
                'success': True
            },
            {
                'filename': 'GLDS608_Flight_01_2.fastq.gz',
                'sample_id': 'GLDS608_Flight_01',
                'read_pair': 2,
                'success': True
            },
            {
                'filename': 'GLDS608_Ground_01_1.fastq.gz',
                'sample_id': 'GLDS608_Ground_01',
                'read_pair': 1,
                'success': True
            },
            {
                'filename': 'GLDS608_Ground_01_2.fastq.gz',
                'sample_id': 'GLDS608_Ground_01',
                'read_pair': 2,
                'success': True
            }
        ]
        
        units_path = os.path.join(self.test_dir, 'units.tsv')
        self.fetcher.create_units_file(download_results, units_path)
        
        self.assertTrue(os.path.exists(units_path))
        
        # Check units file content
        units_df = pd.read_csv(units_path, sep='\t')
        self.assertEqual(len(units_df), 2)  # Two samples
        self.assertIn('sample_id', units_df.columns)
        self.assertIn('condition', units_df.columns)
        self.assertIn('R1', units_df.columns)
        self.assertIn('R2', units_df.columns)
        
        # Check condition assignment
        flight_samples = units_df[units_df['condition'] == 'Flight']
        ground_samples = units_df[units_df['condition'] == 'Ground']
        self.assertEqual(len(flight_samples), 1)
        self.assertEqual(len(ground_samples), 1)
    
    @patch('requests.Session.get')
    def test_api_error_handling(self, mock_get):
        """Test API error handling"""
        # Mock failed API response
        mock_response = MagicMock()
        mock_response.status_code = 404
        mock_response.raise_for_status.side_effect = Exception("Not found")
        mock_get.return_value = mock_response
        
        # Should fall back to mock data
        metadata = self.fetcher.fetch_metadata('GLDS-608')
        self.assertIsNotNone(metadata)
        self.assertEqual(metadata['accession'], 'GLDS-608')
    
    def test_file_validation(self):
        """Test file validation methods"""
        # Test FASTQ file detection
        fastq_files = [
            {'name': 'sample.fastq.gz'},
            {'name': 'sample.fq.gz'},
            {'name': 'sample.fastq'},
            {'name': 'sample.txt'}  # Not FASTQ
        ]
        
        for i, file_info in enumerate(fastq_files):
            is_fastq = self.fetcher._is_fastq_file(file_info)
            if i < 3:  # First three are FASTQ
                self.assertTrue(is_fastq)
            else:  # Last one is not
                self.assertFalse(is_fastq)


class TestDataValidation(unittest.TestCase):
    """Test cases for data validation"""
    
    def setUp(self):
        """Set up test environment"""
        self.test_dir = tempfile.mkdtemp()
    
    def tearDown(self):
        """Clean up test environment"""
        shutil.rmtree(self.test_dir)
    
    def test_manifest_validation(self):
        """Test manifest file validation"""
        # Create valid manifest
        manifest_data = {
            'filename': ['sample1_1.fastq.gz', 'sample1_2.fastq.gz'],
            'sample_id': ['sample1', 'sample1'],
            'read_pair': [1, 2],
            'file_path': ['data/sample1_1.fastq.gz', 'data/sample1_2.fastq.gz'],
            'url': ['http://example.com/1', 'http://example.com/2'],
            'download_date': ['2023-01-01', '2023-01-01'],
            'status': ['success', 'success']
        }
        
        manifest_df = pd.DataFrame(manifest_data)
        manifest_path = os.path.join(self.test_dir, 'manifest.csv')
        manifest_df.to_csv(manifest_path, index=False)
        
        # Test validation
        self.assertTrue(os.path.exists(manifest_path))
        
        # Check required columns
        required_cols = ['filename', 'sample_id', 'file_path', 'status']
        loaded_df = pd.read_csv(manifest_path)
        for col in required_cols:
            self.assertIn(col, loaded_df.columns)
    
    def test_units_validation(self):
        """Test units file validation"""
        # Create valid units file
        units_data = {
            'sample_id': ['sample1', 'sample2'],
            'condition': ['Flight', 'Ground'],
            'group': ['Microgravity', 'Control'],
            'R1': ['data/sample1_1.fastq.gz', 'data/sample2_1.fastq.gz'],
            'R2': ['data/sample1_2.fastq.gz', 'data/sample2_2.fastq.gz']
        }
        
        units_df = pd.DataFrame(units_data)
        units_path = os.path.join(self.test_dir, 'units.tsv')
        units_df.to_csv(units_path, sep='\t', index=False)
        
        # Test validation
        self.assertTrue(os.path.exists(units_path))
        
        # Check required columns
        required_cols = ['sample_id', 'condition']
        loaded_df = pd.read_csv(units_path, sep='\t')
        for col in required_cols:
            self.assertIn(col, loaded_df.columns)
        
        # Check condition values
        conditions = set(loaded_df['condition'])
        expected_conditions = {'Flight', 'Ground'}
        self.assertTrue(conditions.issubset(expected_conditions))


class TestIntegration(unittest.TestCase):
    """Integration tests for download pipeline"""
    
    def setUp(self):
        """Set up test environment"""
        self.test_dir = tempfile.mkdtemp()
        self.config = {
            'genelab_accession': 'GLDS-608',
            'paths': {'raw_data': os.path.join(self.test_dir, 'raw_data')}
        }
    
    def tearDown(self):
        """Clean up test environment"""
        shutil.rmtree(self.test_dir)
    
    def test_complete_download_workflow(self):
        """Test complete download workflow with mock data"""
        fetcher = GenelabFetcher()
        fetcher.config = self.config
        
        # Run download with mock data
        success, download_results = fetcher.download_dataset(
            'GLDS-608', 
            self.config['paths']['raw_data']
        )
        
        # Should succeed with mock data
        self.assertTrue(success)
        self.assertGreater(len(download_results), 0)
        
        # Check that files were created
        raw_data_dir = Path(self.config['paths']['raw_data'])
        self.assertTrue(raw_data_dir.exists())
        
        # Create manifest and units files
        manifest_path = os.path.join(self.test_dir, 'manifest.csv')
        units_path = os.path.join(self.test_dir, 'units.tsv')
        
        fetcher.create_manifest(download_results, manifest_path)
        fetcher.create_units_file(download_results, units_path)
        
        # Validate created files
        self.assertTrue(os.path.exists(manifest_path))
        self.assertTrue(os.path.exists(units_path))
        
        # Check manifest content
        manifest_df = pd.read_csv(manifest_path)
        self.assertGreater(len(manifest_df), 0)
        self.assertTrue(all(manifest_df['status'] == 'success'))
        
        # Check units content
        units_df = pd.read_csv(units_path, sep='\t')
        self.assertGreater(len(units_df), 0)
        self.assertTrue(all(pd.notna(units_df['sample_id'])))


class TestErrorHandling(unittest.TestCase):
    """Test error handling and edge cases"""
    
    def test_empty_metadata(self):
        """Test handling of empty metadata"""
        fetcher = GenelabFetcher()
        
        # Test with empty metadata
        empty_metadata = {'accession': 'TEST', 'files': [], 'samples': []}
        download_files = fetcher.resolve_download_urls(empty_metadata)
        
        # Should fall back to generating mock data
        self.assertIsInstance(download_files, list)
    
    def test_invalid_file_paths(self):
        """Test handling of invalid file paths"""
        fetcher = GenelabFetcher()
        
        # Test with invalid output directory
        file_info = {
            'url': 'http://example.com/test.fastq.gz',
            'filename': 'test.fastq.gz',
            'sample_id': 'test',
            'read_pair': 1,
            'is_mock': True
        }
        
        # This should handle directory creation
        result = fetcher.download_file(file_info, '/tmp/test_download', False)
        # Result depends on permissions, but should not crash
        self.assertIsInstance(result, bool)
    
    def test_malformed_units_data(self):
        """Test handling of malformed units data"""
        fetcher = GenelabFetcher()
        
        # Test with incomplete download results
        incomplete_results = [
            {'filename': 'test.fastq.gz'},  # Missing required fields
        ]
        
        temp_dir = tempfile.mkdtemp()
        try:
            units_path = os.path.join(temp_dir, 'units.tsv')
            # Should handle gracefully without crashing
            fetcher.create_units_file(incomplete_results, units_path)
            
            # File should be created (possibly empty or with default values)
            self.assertTrue(os.path.exists(units_path))
        finally:
            shutil.rmtree(temp_dir)


if __name__ == '__main__':
    # Create test output directory
    test_output_dir = Path('test_results')
    test_output_dir.mkdir(exist_ok=True)
    
    # Run tests with verbose output
    unittest.main(verbosity=2, buffer=True)
