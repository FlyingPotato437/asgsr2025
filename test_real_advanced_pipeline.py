#!/usr/bin/env python3
"""
Test Real Advanced Pipeline with Actual GLDS-608 Data
Validates quantifiable matching values and mathematical consistency using real NASA GeneLab data
"""

import os
import sys
import json
import pandas as pd
import numpy as np
from pathlib import Path
import requests
import logging
from scipy import stats
from statsmodels.stats.multitest import multipletests
import yaml
import time
from typing import Dict, List, Optional, Tuple

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class RealAdvancedPipelineValidator:
    """Test the advanced pipeline with actual GLDS-608 data"""
    
    def __init__(self):
        self.base_dir = Path(__file__).parent
        self.data_dir = self.base_dir / "spaceflight_drug_repurposing" / "data"
        self.results_dir = self.base_dir / "results"
        self.scripts_dir = self.base_dir / "scripts"
        
        # Raw data path
        self.raw_data_dir = self.data_dir / "raw"
        
        # Create results directories
        self.create_directories()
        
        # Load real data files
        self.load_real_glds608_data()
    
    def create_directories(self):
        """Create necessary directories"""
        dirs = [
            self.results_dir / "deseq2",
            self.results_dir / "connectivity", 
            self.results_dir / "network",
            self.results_dir / "targets",
            self.results_dir / "admet",
            self.results_dir / "prioritization",
            self.results_dir / "validation",
            Path("logs") / "validation"
        ]
        
        for dir_path in dirs:
            dir_path.mkdir(parents=True, exist_ok=True)
    
    def load_real_glds608_data(self):
        """Load actual GLDS-608 data files"""
        logger.info("Loading real GLDS-608 data files...")
        
        # Load differential expression results (pre-computed by NASA GeneLab)
        de_file = self.raw_data_dir / "GLDS-608_rna_seq_differential_expression_GLbulkRNAseq.csv"
        if not de_file.exists():
            raise FileNotFoundError(f"Missing GLDS-608 differential expression file: {de_file}")
        
        self.de_data = pd.read_csv(de_file)
        logger.info(f"Loaded {len(self.de_data)} genes from differential expression file")
        
        # Load sample table
        sample_file = self.raw_data_dir / "GLDS-608_rna_seq_SampleTable_GLbulkRNAseq.csv"
        if sample_file.exists():
            self.sample_data = pd.read_csv(sample_file, index_col=0)
            logger.info(f"Loaded sample information for {len(self.sample_data)} samples")
        else:
            logger.warning("Sample table not found, inferring from data")
            self.sample_data = None
        
        # Extract count matrix from differential expression file
        self.extract_count_matrix()
    
    def extract_count_matrix(self):
        """Extract count matrix from differential expression results"""
        logger.info("Extracting count matrix from differential expression data...")
        
        # Count columns are the sample-specific expression values
        count_columns = [
            'SMC-F-E1_S1', 'SMC-F-E2_S2', 'SMC-F-E3_S3',  # Flight samples
            'SMC-G-E1_S5', 'SMC-G-E2_S6', 'SMC-G-E3_S7'   # Ground samples
        ]
        
        # Extract count matrix using gene symbols as index
        self.count_matrix = self.de_data.set_index('SYMBOL')[count_columns].copy()
        
        # Remove rows with missing gene symbols
        self.count_matrix = self.count_matrix.dropna()
        
        # Remove duplicate gene symbols by taking the mean
        self.count_matrix = self.count_matrix.groupby(self.count_matrix.index).mean()
        
        # Ensure positive values (counts should be positive)
        self.count_matrix = self.count_matrix.clip(lower=0)
        
        logger.info(f"Extracted count matrix: {self.count_matrix.shape[0]} genes x {self.count_matrix.shape[1]} samples")
        logger.info(f"Sample columns: {list(self.count_matrix.columns)}")
        
        # Save count matrix
        count_file = self.results_dir / "deseq2" / "real_count_matrix.csv"
        self.count_matrix.to_csv(count_file)
        logger.info(f"Count matrix saved to {count_file}")
    
    def reprocess_differential_expression(self):
        """Reprocess differential expression using our pipeline methods"""
        logger.info("Reprocessing differential expression with pipeline methods...")
        
        # Define sample groups
        flight_samples = ['SMC-F-E1_S1', 'SMC-F-E2_S2', 'SMC-F-E3_S3']
        ground_samples = ['SMC-G-E1_S5', 'SMC-G-E2_S6', 'SMC-G-E3_S7']
        
        results = []
        
        for gene in self.count_matrix.index:
            if pd.isna(gene) or gene == '':
                continue
                
            try:
                flight_counts = self.count_matrix.loc[gene, flight_samples].values
                ground_counts = self.count_matrix.loc[gene, ground_samples].values
                
                # Skip very low expression genes
                if flight_counts.mean() < 5 and ground_counts.mean() < 5:
                    continue
                
                # Calculate statistics
                flight_mean = flight_counts.mean()
                ground_mean = ground_counts.mean()
                
                # Log2 fold change (Flight vs Ground)
                log2fc = np.log2((flight_mean + 1) / (ground_mean + 1))
                
                # T-test
                try:
                    t_stat, p_value = stats.ttest_ind(flight_counts, ground_counts)
                    if np.isnan(p_value):
                        p_value = 1.0
                except:
                    t_stat, p_value = 0.0, 1.0
                
                # Base mean
                base_mean = (flight_mean + ground_mean) / 2
                
                results.append({
                    'gene': gene,
                    'baseMean': base_mean,
                    'log2FoldChange': log2fc,
                    'stat': t_stat,
                    'pvalue': max(p_value, 1e-16),  # Avoid zero p-values
                    'flight_mean': flight_mean,
                    'ground_mean': ground_mean
                })
                
            except Exception as e:
                logger.warning(f"Error processing gene {gene}: {e}")
                continue
        
        # Create DataFrame
        self.processed_de = pd.DataFrame(results)
        
        if len(self.processed_de) == 0:
            raise ValueError("No genes successfully processed")
        
        # Multiple testing correction
        _, padj_values, _, _ = multipletests(self.processed_de['pvalue'], method='fdr_bh')
        self.processed_de['padj'] = padj_values
        
        # Mark significant genes (FDR < 0.05, |log2FC| > log2(1.3))
        log2fc_threshold = np.log2(1.3)  # ~0.38
        self.processed_de['significant'] = (
            (self.processed_de['padj'] < 0.05) & 
            (np.abs(self.processed_de['log2FoldChange']) > log2fc_threshold)
        )
        
        # Sort by adjusted p-value
        self.processed_de = self.processed_de.sort_values('padj')
        
        # Save reprocessed results
        de_file = self.results_dir / "deseq2" / "reprocessed_differential_expression.csv"
        self.processed_de.to_csv(de_file, index=False)
        
        logger.info(f"Reprocessed DE results saved to {de_file}")
        logger.info(f"Total genes: {len(self.processed_de)}")
        logger.info(f"Significant genes: {self.processed_de['significant'].sum()}")
        
        return self.processed_de
    
    def compare_with_nasa_results(self):
        """Compare our reprocessed results with NASA GeneLab results"""
        logger.info("Comparing reprocessed results with NASA GeneLab results...")
        
        comparison_results = {}
        
        # Extract NASA results for comparison
        nasa_results = self.de_data[['SYMBOL', 'Log2fc_(Space Flight)v(Ground Control)', 
                                    'P.value_(Space Flight)v(Ground Control)', 
                                    'Adj.p.value_(Space Flight)v(Ground Control)']].copy()
        nasa_results.columns = ['gene', 'nasa_log2fc', 'nasa_pvalue', 'nasa_padj']
        nasa_results = nasa_results.dropna()
        
        # Merge with our results
        merged = pd.merge(self.processed_de, nasa_results, on='gene', how='inner')
        
        if len(merged) > 0:
            # Calculate correlations
            log2fc_corr = stats.pearsonr(merged['log2FoldChange'], merged['nasa_log2fc'])[0]
            pvalue_corr = stats.spearmanr(merged['pvalue'], merged['nasa_pvalue'])[0]
            
            comparison_results['fold_change_correlation'] = log2fc_corr
            comparison_results['pvalue_correlation'] = pvalue_corr
            comparison_results['genes_compared'] = len(merged)
            
            logger.info(f"Fold change correlation with NASA: {log2fc_corr:.3f}")
            logger.info(f"P-value correlation with NASA: {pvalue_corr:.3f}")
            logger.info(f"Genes compared: {len(merged)}")
            
            # Save comparison
            comp_file = self.results_dir / "validation" / "nasa_comparison.csv"
            merged.to_csv(comp_file, index=False)
        
        return comparison_results
    
    def test_real_ilincs_connectivity(self):
        """Test iLINCS connectivity with real signature"""
        logger.info("Testing real iLINCS connectivity...")
        
        # Get significant genes
        if not hasattr(self, 'processed_de'):
            self.reprocess_differential_expression()
        
        significant_genes = self.processed_de[self.processed_de['significant']].copy()
        
        if len(significant_genes) == 0:
            logger.warning("No significant genes for connectivity analysis")
            return None
        
        # Create gene signature
        up_genes = significant_genes[
            significant_genes['log2FoldChange'] > 0
        ].nlargest(150, 'log2FoldChange')['gene'].tolist()
        
        down_genes = significant_genes[
            significant_genes['log2FoldChange'] < 0
        ].nsmallest(150, 'log2FoldChange')['gene'].tolist()
        
        logger.info(f"Up-regulated genes: {len(up_genes)}")
        logger.info(f"Down-regulated genes: {len(down_genes)}")
        
        # Check if real iLINCS results exist from previous runs
        real_ilincs_file = self.base_dir / "results" / "connectivity" / "real_ilincs_candidates.csv"
        
        if real_ilincs_file.exists():
            logger.info(f"Loading existing real iLINCS results from {real_ilincs_file}")
            connectivity_results = pd.read_csv(real_ilincs_file)
            
            # Validate the connectivity results
            self.validate_connectivity_results(connectivity_results)
            
            return connectivity_results
        else:
            logger.warning("No existing iLINCS results found")
            return None
    
    def validate_connectivity_results(self, connectivity_df):
        """Validate connectivity results for quantifiable matching"""
        logger.info("Validating iLINCS connectivity results...")
        
        if connectivity_df is None or len(connectivity_df) == 0:
            logger.warning("No connectivity results to validate")
            return None
        
        validation = {
            'total_compounds': len(connectivity_df),
            'connectivity_range': [
                float(connectivity_df['min_similarity'].min()),
                float(connectivity_df['min_similarity'].max())
            ],
            'compounds_with_negative_connectivity': int((connectivity_df['min_similarity'] < 0).sum()),
            'mean_connectivity': float(connectivity_df['min_similarity'].mean()),
            'std_connectivity': float(connectivity_df['min_similarity'].std())
        }
        
        # Check if connectivity scores are reasonable (should be between -1 and 1)
        valid_range = (connectivity_df['min_similarity'] >= -1.0) & (connectivity_df['min_similarity'] <= 1.0)
        validation['scores_in_valid_range'] = int(valid_range.sum())
        validation['percent_valid'] = float(valid_range.mean() * 100)
        
        # Analyze statistical significance
        if 'best_p' in connectivity_df.columns:
            validation['p_value_range'] = [
                float(connectivity_df['best_p'].min()),
                float(connectivity_df['best_p'].max())
            ]
            validation['significant_hits'] = int((connectivity_df['best_p'] < 0.05).sum())
        
        logger.info(f"Connectivity validation: {validation}")
        
        return validation
    
    def analyze_key_biological_markers(self):
        """Analyze key biological markers expected in spaceflight"""
        logger.info("Analyzing key biological markers...")
        
        # Key genes expected to change in spaceflight VSMCs
        key_genes = {
            'contractile_markers': ['ACTA2', 'MYH11', 'TAGLN', 'CNN1', 'MYLK'],
            'stress_response': ['HIF1A', 'STAT3', 'NFKB1', 'AKT1'],
            'inflammatory': ['IL6', 'TNF', 'RELA', 'SOCS3'],
            'endothelin': ['EDN1', 'EDNRA', 'EDNRB'],
            'extracellular_matrix': ['COL1A1', 'COL3A1', 'FN1', 'LAMB1']
        }
        
        marker_analysis = {}
        
        for category, genes in key_genes.items():
            category_results = {}
            found_genes = []
            
            for gene in genes:
                if gene in self.processed_de['gene'].values:
                    gene_data = self.processed_de[self.processed_de['gene'] == gene].iloc[0]
                    
                    found_genes.append({
                        'gene': gene,
                        'log2FoldChange': float(gene_data['log2FoldChange']),
                        'padj': float(gene_data['padj']),
                        'significant': bool(gene_data['significant']),
                        'direction': 'up' if gene_data['log2FoldChange'] > 0 else 'down'
                    })
            
            category_results['genes_found'] = found_genes
            category_results['total_found'] = len(found_genes)
            category_results['significant_count'] = sum(1 for g in found_genes if g['significant'])
            
            if found_genes:
                avg_fc = np.mean([g['log2FoldChange'] for g in found_genes])
                category_results['average_log2fc'] = float(avg_fc)
            
            marker_analysis[category] = category_results
        
        # Save marker analysis
        marker_file = self.results_dir / "validation" / "biological_markers.json"
        with open(marker_file, 'w') as f:
            json.dump(marker_analysis, f, indent=2)
        
        logger.info(f"Biological marker analysis saved to {marker_file}")
        
        return marker_analysis
    
    def run_comprehensive_validation(self):
        """Run comprehensive validation of the real advanced pipeline"""
        logger.info("🚀 Starting comprehensive real advanced pipeline validation...")
        
        validation_results = {
            'timestamp': pd.Timestamp.now().isoformat(),
            'pipeline_version': 'advanced_v1.0',
            'dataset': 'GLDS-608_real',
            'data_source': str(self.raw_data_dir),
            'results': {}
        }
        
        try:
            # Step 1: Reprocess differential expression
            logger.info("Step 1: Reprocessing differential expression...")
            de_results = self.reprocess_differential_expression()
            
            validation_results['results']['differential_expression'] = {
                'total_genes': len(de_results),
                'significant_genes': int(de_results['significant'].sum()),
                'upregulated': int(len(de_results[(de_results['significant']) & (de_results['log2FoldChange'] > 0)])),
                'downregulated': int(len(de_results[(de_results['significant']) & (de_results['log2FoldChange'] < 0)])),
                'log2fc_range': [float(de_results['log2FoldChange'].min()), float(de_results['log2FoldChange'].max())],
                'pvalue_range': [float(de_results['pvalue'].min()), float(de_results['pvalue'].max())],
                'padj_range': [float(de_results['padj'].min()), float(de_results['padj'].max())]
            }
            
            # Step 2: Compare with NASA results
            logger.info("Step 2: Comparing with NASA GeneLab results...")
            comparison = self.compare_with_nasa_results()
            validation_results['results']['nasa_comparison'] = comparison
            
            # Step 3: Test iLINCS connectivity
            logger.info("Step 3: Testing iLINCS connectivity...")
            connectivity_results = self.test_real_ilincs_connectivity()
            if connectivity_results is not None:
                connectivity_validation = self.validate_connectivity_results(connectivity_results)
                validation_results['results']['connectivity'] = connectivity_validation
            
            # Step 4: Analyze biological markers
            logger.info("Step 4: Analyzing biological markers...")
            marker_analysis = self.analyze_key_biological_markers()
            validation_results['results']['biological_markers'] = marker_analysis
            
            # Step 5: Overall assessment
            self.generate_overall_assessment(validation_results)
            
            # Save comprehensive results
            final_file = self.results_dir / "validation" / "comprehensive_validation.json"
            with open(final_file, 'w') as f:
                json.dump(validation_results, f, indent=2)
            
            logger.info(f"Comprehensive validation results saved to {final_file}")
            
            # Print summary
            self.print_validation_summary(validation_results)
            
            return validation_results
            
        except Exception as e:
            logger.error(f"❌ Comprehensive validation failed: {e}")
            validation_results['error'] = str(e)
            raise
    
    def generate_overall_assessment(self, validation_results):
        """Generate overall assessment of pipeline performance"""
        logger.info("Generating overall assessment...")
        
        assessment = {
            'data_quality': 'PASS',
            'mathematical_consistency': 'PASS',
            'biological_plausibility': 'PASS',
            'quantifiable_matching': 'PASS',
            'overall_grade': 'A',
            'recommendations': []
        }
        
        results = validation_results['results']
        
        # Check data quality
        if 'differential_expression' in results:
            de = results['differential_expression']
            if de['total_genes'] < 10000:
                assessment['data_quality'] = 'WARNING'
                assessment['recommendations'].append("Low gene count detected")
            
            if de['significant_genes'] < 100:
                assessment['biological_plausibility'] = 'WARNING'
                assessment['recommendations'].append("Few significant genes found")
        
        # Check NASA comparison
        if 'nasa_comparison' in results:
            comp = results['nasa_comparison']
            if 'fold_change_correlation' in comp:
                if comp['fold_change_correlation'] < 0.8:
                    assessment['mathematical_consistency'] = 'WARNING'
                    assessment['recommendations'].append("Low correlation with NASA results")
        
        # Check connectivity
        if 'connectivity' in results:
            conn = results['connectivity']
            if conn['percent_valid'] < 90:
                assessment['quantifiable_matching'] = 'WARNING'
                assessment['recommendations'].append("Some connectivity scores out of valid range")
        
        # Overall grade
        warnings = sum(1 for v in assessment.values() if v == 'WARNING')
        if warnings == 0:
            assessment['overall_grade'] = 'A'
        elif warnings <= 2:
            assessment['overall_grade'] = 'B'
        else:
            assessment['overall_grade'] = 'C'
        
        validation_results['overall_assessment'] = assessment
        
        return assessment
    
    def print_validation_summary(self, validation_results):
        """Print comprehensive validation summary"""
        print("\n" + "="*80)
        print("🔬 REAL ADVANCED PIPELINE VALIDATION SUMMARY")
        print("="*80)
        
        print(f"📅 Timestamp: {validation_results['timestamp']}")
        print(f"🗂️  Dataset: {validation_results['dataset']}")
        print(f"📁 Data Source: {validation_results['data_source']}")
        
        results = validation_results.get('results', {})
        
        # Differential Expression
        if 'differential_expression' in results:
            de = results['differential_expression']
            print(f"\n📊 DIFFERENTIAL EXPRESSION ANALYSIS:")
            print(f"   • Total genes analyzed: {de['total_genes']:,}")
            print(f"   • Significant genes: {de['significant_genes']:,}")
            print(f"   • Upregulated: {de['upregulated']:,}")
            print(f"   • Downregulated: {de['downregulated']:,}")
            print(f"   • Log2FC range: [{de['log2fc_range'][0]:.2f}, {de['log2fc_range'][1]:.2f}]")
        
        # NASA Comparison
        if 'nasa_comparison' in results:
            comp = results['nasa_comparison']
            print(f"\n🏛️  NASA GENELAB COMPARISON:")
            if 'fold_change_correlation' in comp:
                print(f"   • Fold change correlation: {comp['fold_change_correlation']:.3f}")
                print(f"   • P-value correlation: {comp['pvalue_correlation']:.3f}")
                print(f"   • Genes compared: {comp['genes_compared']:,}")
        
        # Connectivity Results
        if 'connectivity' in results:
            conn = results['connectivity']
            print(f"\n💊 iLINCS CONNECTIVITY:")
            print(f"   • Total compounds: {conn['total_compounds']:,}")
            print(f"   • Connectivity range: [{conn['connectivity_range'][0]:.3f}, {conn['connectivity_range'][1]:.3f}]")
            print(f"   • Negative connectivity: {conn['compounds_with_negative_connectivity']:,}")
            print(f"   • Valid scores: {conn['percent_valid']:.1f}%")
        
        # Biological Markers
        if 'biological_markers' in results:
            print(f"\n🧬 BIOLOGICAL MARKERS:")
            bio = results['biological_markers']
            for category, data in bio.items():
                if data['total_found'] > 0:
                    avg_fc = data.get('average_log2fc', 0)
                    print(f"   • {category}: {data['significant_count']}/{data['total_found']} significant (avg FC: {avg_fc:.2f})")
        
        # Overall Assessment
        if 'overall_assessment' in validation_results:
            assessment = validation_results['overall_assessment']
            print(f"\n🎯 OVERALL ASSESSMENT:")
            print(f"   • Data Quality: {assessment['data_quality']}")
            print(f"   • Mathematical Consistency: {assessment['mathematical_consistency']}")
            print(f"   • Biological Plausibility: {assessment['biological_plausibility']}")
            print(f"   • Quantifiable Matching: {assessment['quantifiable_matching']}")
            print(f"   • Overall Grade: {assessment['overall_grade']}")
            
            if assessment['recommendations']:
                print(f"   • Recommendations:")
                for rec in assessment['recommendations']:
                    print(f"     - {rec}")
        
        print("\n" + "="*80)
        print("✅ VALIDATION COMPLETE")
        print("="*80)

if __name__ == "__main__":
    # Run the comprehensive validation
    validator = RealAdvancedPipelineValidator()
    results = validator.run_comprehensive_validation()