#!/usr/bin/env python3
"""
Comprehensive Pipeline Validation
End-to-end validation and quality control for the spaceflight drug repurposing pipeline
"""

import os
import sys
import json
import logging
import pandas as pd
import numpy as np
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any
import yaml
from datetime import datetime
import hashlib
import subprocess
import traceback
from dataclasses import dataclass
import matplotlib.pyplot as plt
import seaborn as sns


@dataclass
class ValidationResult:
    """Container for validation results"""
    component: str
    test_name: str
    status: str  # 'PASS', 'FAIL', 'WARNING', 'SKIP'
    message: str
    details: Dict[str, Any]
    execution_time: float


class PipelineValidator:
    """Comprehensive pipeline validation and quality control"""
    
    def __init__(self, config_path: str = "workflow/config.yaml"):
        """Initialize pipeline validator"""
        self.setup_logging()
        self.load_config(config_path)
        self.validation_results = []
        self.start_time = datetime.now()
        
    def setup_logging(self):
        """Setup logging configuration"""
        # Create logs directory
        Path("logs/validation").mkdir(parents=True, exist_ok=True)
        
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler('logs/validation/pipeline_validation.log'),
                logging.StreamHandler()
            ]
        )
        self.logger = logging.getLogger(__name__)
        
    def load_config(self, config_path: str):
        """Load pipeline configuration"""
        try:
            with open(config_path, 'r') as f:
                self.config = yaml.safe_load(f)
        except FileNotFoundError:
            self.logger.warning(f"Config file {config_path} not found, using minimal config")
            self.config = {
                'validation': {
                    'min_samples_per_group': 3,
                    'min_genes_detected': 10000,
                    'max_mitochondrial_pct': 20
                }
            }
    
    def run_validation(self, components: Optional[List[str]] = None) -> Dict[str, Any]:
        """
        Run comprehensive pipeline validation
        
        Args:
            components: List of components to validate. If None, validate all.
            
        Returns:
            Dictionary with validation summary
        """
        self.logger.info("Starting comprehensive pipeline validation")
        
        # Define all validation components
        all_components = [
            'environment', 'data_download', 'preprocessing', 'deseq2',
            'qc_metrics', 'signatures', 'gsea', 'network', 'ilincs',
            'drugbank', 'admet', 'prioritization', 'novelty', 'integration'
        ]
        
        components_to_validate = components if components else all_components
        
        # Run validation for each component
        for component in components_to_validate:
            self.logger.info(f"Validating component: {component}")
            try:
                if hasattr(self, f'validate_{component}'):
                    getattr(self, f'validate_{component}')()
                else:
                    self._add_result(component, 'unknown_component', 'SKIP', 
                                   f"No validation method for {component}", {}, 0.0)
            except Exception as e:
                self.logger.error(f"Validation failed for {component}: {str(e)}")
                self._add_result(component, 'validation_error', 'FAIL', 
                               f"Validation error: {str(e)}", 
                               {'traceback': traceback.format_exc()}, 0.0)
        
        # Generate validation summary
        summary = self._generate_validation_summary()
        
        # Export results
        self._export_validation_results(summary)
        
        self.logger.info("Pipeline validation completed")
        return summary
    
    def _add_result(self, component: str, test_name: str, status: str, 
                   message: str, details: Dict, execution_time: float):
        """Add validation result"""
        result = ValidationResult(
            component=component,
            test_name=test_name,
            status=status,
            message=message,
            details=details,
            execution_time=execution_time
        )
        self.validation_results.append(result)
    
    def _time_execution(self, func):
        """Decorator to time function execution"""
        def wrapper(*args, **kwargs):
            start_time = datetime.now()
            result = func(*args, **kwargs)
            end_time = datetime.now()
            execution_time = (end_time - start_time).total_seconds()
            return result, execution_time
        return wrapper
    
    def validate_environment(self):
        """Validate computational environment"""
        start_time = datetime.now()
        
        # Check Python version
        python_version = sys.version_info
        if python_version >= (3, 8):
            self._add_result('environment', 'python_version', 'PASS',
                           f"Python {python_version.major}.{python_version.minor} is supported",
                           {'version': str(python_version)}, 0.0)
        else:
            self._add_result('environment', 'python_version', 'FAIL',
                           f"Python {python_version.major}.{python_version.minor} is too old",
                           {'version': str(python_version)}, 0.0)
        
        # Check required packages
        required_packages = [
            'pandas', 'numpy', 'scipy', 'matplotlib', 'seaborn',
            'requests', 'pyyaml', 'jsonschema', 'tqdm', 'tenacity'
        ]
        
        missing_packages = []
        for package in required_packages:
            try:
                __import__(package)
            except ImportError:
                missing_packages.append(package)
        
        if not missing_packages:
            self._add_result('environment', 'required_packages', 'PASS',
                           "All required packages are available",
                           {'packages': required_packages}, 0.0)
        else:
            self._add_result('environment', 'required_packages', 'FAIL',
                           f"Missing packages: {missing_packages}",
                           {'missing': missing_packages}, 0.0)
        
        # Check R installation
        try:
            result = subprocess.run(['Rscript', '--version'], capture_output=True, text=True)
            if result.returncode == 0:
                self._add_result('environment', 'r_installation', 'PASS',
                               "R is installed and accessible",
                               {'version': result.stdout.strip()}, 0.0)
            else:
                self._add_result('environment', 'r_installation', 'FAIL',
                               "R is not accessible", {}, 0.0)
        except FileNotFoundError:
            self._add_result('environment', 'r_installation', 'FAIL',
                           "R is not installed", {}, 0.0)
        
        # Check disk space
        try:
            statvfs = os.statvfs('.')
            free_space_gb = (statvfs.f_frsize * statvfs.f_bavail) / (1024**3)
            
            if free_space_gb >= 10:
                self._add_result('environment', 'disk_space', 'PASS',
                               f"Sufficient disk space: {free_space_gb:.1f} GB",
                               {'free_space_gb': free_space_gb}, 0.0)
            elif free_space_gb >= 5:
                self._add_result('environment', 'disk_space', 'WARNING',
                               f"Limited disk space: {free_space_gb:.1f} GB",
                               {'free_space_gb': free_space_gb}, 0.0)
            else:
                self._add_result('environment', 'disk_space', 'FAIL',
                               f"Insufficient disk space: {free_space_gb:.1f} GB",
                               {'free_space_gb': free_space_gb}, 0.0)
        except Exception as e:
            self._add_result('environment', 'disk_space', 'WARNING',
                           f"Could not check disk space: {str(e)}", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_data_download(self):
        """Validate data download results"""
        start_time = datetime.now()
        
        # Check manifest file
        manifest_path = "results/download/manifest.csv"
        if Path(manifest_path).exists():
            try:
                manifest_df = pd.read_csv(manifest_path)
                
                # Check required columns
                required_cols = ['filename', 'sample_id', 'file_path', 'status']
                missing_cols = [col for col in required_cols if col not in manifest_df.columns]
                
                if not missing_cols:
                    successful_downloads = len(manifest_df[manifest_df['status'] == 'success'])
                    total_files = len(manifest_df)
                    
                    if successful_downloads == total_files:
                        self._add_result('data_download', 'manifest_validation', 'PASS',
                                       f"All {total_files} files downloaded successfully",
                                       {'total': total_files, 'successful': successful_downloads}, 0.0)
                    elif successful_downloads / total_files >= 0.8:
                        self._add_result('data_download', 'manifest_validation', 'WARNING',
                                       f"{successful_downloads}/{total_files} files downloaded",
                                       {'total': total_files, 'successful': successful_downloads}, 0.0)
                    else:
                        self._add_result('data_download', 'manifest_validation', 'FAIL',
                                       f"Only {successful_downloads}/{total_files} files downloaded",
                                       {'total': total_files, 'successful': successful_downloads}, 0.0)
                else:
                    self._add_result('data_download', 'manifest_validation', 'FAIL',
                                   f"Missing columns in manifest: {missing_cols}",
                                   {'missing_columns': missing_cols}, 0.0)
                    
            except Exception as e:
                self._add_result('data_download', 'manifest_validation', 'FAIL',
                               f"Could not read manifest: {str(e)}", {}, 0.0)
        else:
            self._add_result('data_download', 'manifest_validation', 'FAIL',
                           "Manifest file not found", {}, 0.0)
        
        # Check units file
        units_path = "workflow/units.tsv"
        if Path(units_path).exists():
            try:
                units_df = pd.read_csv(units_path, sep='\t')
                
                # Validate units file structure
                required_cols = ['sample_id', 'condition']
                missing_cols = [col for col in required_cols if col not in units_df.columns]
                
                if not missing_cols:
                    # Check sample distribution
                    condition_counts = units_df['condition'].value_counts()
                    min_samples = self.config.get('validation', {}).get('min_samples_per_group', 3)
                    
                    insufficient_groups = [cond for cond, count in condition_counts.items() 
                                         if count < min_samples]
                    
                    if not insufficient_groups:
                        self._add_result('data_download', 'units_validation', 'PASS',
                                       f"Units file valid with {len(units_df)} samples",
                                       {'sample_counts': dict(condition_counts)}, 0.0)
                    else:
                        self._add_result('data_download', 'units_validation', 'WARNING',
                                       f"Groups with few samples: {insufficient_groups}",
                                       {'sample_counts': dict(condition_counts)}, 0.0)
                else:
                    self._add_result('data_download', 'units_validation', 'FAIL',
                                   f"Missing columns in units file: {missing_cols}",
                                   {'missing_columns': missing_cols}, 0.0)
                    
            except Exception as e:
                self._add_result('data_download', 'units_validation', 'FAIL',
                               f"Could not read units file: {str(e)}", {}, 0.0)
        else:
            self._add_result('data_download', 'units_validation', 'FAIL',
                           "Units file not found", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_preprocessing(self):
        """Validate preprocessing results"""
        start_time = datetime.now()
        
        # Check for expected preprocessing outputs
        expected_files = [
            "results/multiqc/multiqc_report.html",
            "results/multiqc/multiqc_data.json"
        ]
        
        missing_files = [f for f in expected_files if not Path(f).exists()]
        
        if not missing_files:
            self._add_result('preprocessing', 'output_files', 'PASS',
                           "All preprocessing output files found", 
                           {'files': expected_files}, 0.0)
        else:
            self._add_result('preprocessing', 'output_files', 'WARNING',
                           f"Missing preprocessing files: {missing_files}",
                           {'missing': missing_files}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_deseq2(self):
        """Validate DESeq2 analysis results"""
        start_time = datetime.now()
        
        # Check DESeq2 output files
        deseq2_files = {
            "results/deseq2/de_full.csv": "Full differential expression results",
            "results/deseq2/deg_sig.csv": "Significant genes",
            "results/deseq2/ranked.rnk": "Ranked gene list",
            "results/deseq2/counts_matrix.csv": "Normalized counts",
            "results/deseq2/summary_stats.json": "Summary statistics"
        }
        
        missing_files = []
        for file_path, description in deseq2_files.items():
            if not Path(file_path).exists():
                missing_files.append(file_path)
        
        if not missing_files:
            try:
                # Validate DE results
                de_results = pd.read_csv("results/deseq2/de_full.csv")
                
                # Check required columns
                required_cols = ['gene_id', 'log2FoldChange', 'padj']
                missing_cols = [col for col in required_cols if col not in de_results.columns]
                
                if not missing_cols:
                    # Check data quality
                    total_genes = len(de_results)
                    sig_genes = len(de_results[de_results['padj'] < 0.05])
                    
                    min_genes = self.config.get('validation', {}).get('min_genes_detected', 10000)
                    
                    if total_genes >= min_genes:
                        self._add_result('deseq2', 'results_validation', 'PASS',
                                       f"DESeq2 analysis valid: {total_genes} genes, {sig_genes} significant",
                                       {'total_genes': total_genes, 'significant_genes': sig_genes}, 0.0)
                    else:
                        self._add_result('deseq2', 'results_validation', 'WARNING',
                                       f"Few genes detected: {total_genes} (expected >= {min_genes})",
                                       {'total_genes': total_genes, 'expected_min': min_genes}, 0.0)
                else:
                    self._add_result('deseq2', 'results_validation', 'FAIL',
                                   f"Missing columns in DE results: {missing_cols}",
                                   {'missing_columns': missing_cols}, 0.0)
                    
            except Exception as e:
                self._add_result('deseq2', 'results_validation', 'FAIL',
                               f"Could not validate DE results: {str(e)}", {}, 0.0)
        else:
            self._add_result('deseq2', 'results_validation', 'FAIL',
                           f"Missing DESeq2 files: {missing_files}",
                           {'missing_files': missing_files}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_qc_metrics(self):
        """Validate QC metrics"""
        start_time = datetime.now()
        
        qc_files = [
            "results/qc/qc_summary.json",
            "results/qc/fastqc_metrics.csv",
            "results/qc/alignment_metrics.csv"
        ]
        
        existing_files = [f for f in qc_files if Path(f).exists()]
        
        if len(existing_files) >= 1:
            try:
                # Load QC summary if available
                if Path("results/qc/qc_summary.json").exists():
                    with open("results/qc/qc_summary.json", 'r') as f:
                        qc_summary = json.load(f)
                    
                    validation_passed = qc_summary.get('validation', {}).get('overall_pass', False)
                    
                    if validation_passed:
                        self._add_result('qc_metrics', 'quality_validation', 'PASS',
                                       "QC validation passed",
                                       {'qc_summary': qc_summary.get('summary', {})}, 0.0)
                    else:
                        self._add_result('qc_metrics', 'quality_validation', 'WARNING',
                                       "QC validation found issues",
                                       {'qc_summary': qc_summary.get('summary', {})}, 0.0)
                else:
                    self._add_result('qc_metrics', 'quality_validation', 'WARNING',
                                   f"QC files found but no summary: {existing_files}",
                                   {'existing_files': existing_files}, 0.0)
                    
            except Exception as e:
                self._add_result('qc_metrics', 'quality_validation', 'FAIL',
                               f"Could not validate QC metrics: {str(e)}", {}, 0.0)
        else:
            self._add_result('qc_metrics', 'quality_validation', 'FAIL',
                           "No QC metric files found", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_signatures(self):
        """Validate gene signature results"""
        start_time = datetime.now()
        
        signature_files = [
            "results/signatures/cmap_query_signature.csv",
            "results/signatures/ilincs_ranked_list.rnk",
            "results/signatures/drug_query_up.txt",
            "results/signatures/drug_query_down.txt"
        ]
        
        existing_files = [f for f in signature_files if Path(f).exists()]
        
        if len(existing_files) >= 2:
            try:
                # Validate signature content
                if Path("results/signatures/cmap_query_signature.csv").exists():
                    signature_df = pd.read_csv("results/signatures/cmap_query_signature.csv")
                    
                    up_genes = len(signature_df[signature_df['direction'] == 'up'])
                    down_genes = len(signature_df[signature_df['direction'] == 'down'])
                    
                    if up_genes > 0 and down_genes > 0:
                        self._add_result('signatures', 'signature_validation', 'PASS',
                                       f"Valid signatures: {up_genes} up, {down_genes} down genes",
                                       {'up_genes': up_genes, 'down_genes': down_genes}, 0.0)
                    else:
                        self._add_result('signatures', 'signature_validation', 'WARNING',
                                       f"Unbalanced signature: {up_genes} up, {down_genes} down genes",
                                       {'up_genes': up_genes, 'down_genes': down_genes}, 0.0)
                else:
                    self._add_result('signatures', 'signature_validation', 'WARNING',
                                   f"Signature files found but could not validate content",
                                   {'existing_files': existing_files}, 0.0)
                    
            except Exception as e:
                self._add_result('signatures', 'signature_validation', 'FAIL',
                               f"Could not validate signatures: {str(e)}", {}, 0.0)
        else:
            self._add_result('signatures', 'signature_validation', 'FAIL',
                           f"Insufficient signature files: {len(existing_files)}/4",
                           {'existing_files': existing_files}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_gsea(self):
        """Validate GSEA results"""
        start_time = datetime.now()
        
        gsea_files = [
            "results/gsea/gsea_all_results.csv",
            "results/gsea/gsea_significant.csv",
            "results/gsea/gsea_summary.json"
        ]
        
        existing_files = [f for f in gsea_files if Path(f).exists()]
        
        if len(existing_files) >= 1:
            try:
                if Path("results/gsea/gsea_all_results.csv").exists():
                    gsea_df = pd.read_csv("results/gsea/gsea_all_results.csv")
                    
                    total_pathways = len(gsea_df)
                    sig_pathways = len(gsea_df[gsea_df['padj'] < 0.05])
                    
                    if total_pathways > 0:
                        self._add_result('gsea', 'pathway_enrichment', 'PASS',
                                       f"GSEA completed: {total_pathways} pathways, {sig_pathways} significant",
                                       {'total_pathways': total_pathways, 'significant': sig_pathways}, 0.0)
                    else:
                        self._add_result('gsea', 'pathway_enrichment', 'FAIL',
                                       "No pathways found in GSEA results", {}, 0.0)
                else:
                    self._add_result('gsea', 'pathway_enrichment', 'WARNING',
                                   "GSEA files present but results not validated",
                                   {'existing_files': existing_files}, 0.0)
                    
            except Exception as e:
                self._add_result('gsea', 'pathway_enrichment', 'FAIL',
                               f"Could not validate GSEA results: {str(e)}", {}, 0.0)
        else:
            self._add_result('gsea', 'pathway_enrichment', 'FAIL',
                           "No GSEA result files found", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_network(self):
        """Validate network analysis results"""
        start_time = datetime.now()
        
        network_files = [
            "results/network/hub_genes.csv",
            "results/network/centrality_measures.csv",
            "results/network/network_summary.json"
        ]
        
        existing_files = [f for f in network_files if Path(f).exists()]
        
        if len(existing_files) >= 1:
            try:
                if Path("results/network/hub_genes.csv").exists():
                    hub_df = pd.read_csv("results/network/hub_genes.csv")
                    
                    n_hubs = len(hub_df)
                    
                    if n_hubs > 0:
                        self._add_result('network', 'hub_identification', 'PASS',
                                       f"Network analysis completed: {n_hubs} hub genes identified",
                                       {'hub_genes': n_hubs}, 0.0)
                    else:
                        self._add_result('network', 'hub_identification', 'WARNING',
                                       "No hub genes identified", {}, 0.0)
                else:
                    self._add_result('network', 'hub_identification', 'WARNING',
                                   "Network files present but hubs not validated",
                                   {'existing_files': existing_files}, 0.0)
                    
            except Exception as e:
                self._add_result('network', 'hub_identification', 'FAIL',
                               f"Could not validate network results: {str(e)}", {}, 0.0)
        else:
            self._add_result('network', 'hub_identification', 'FAIL',
                           "No network analysis files found", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_ilincs(self):
        """Validate iLINCS connectivity results"""
        start_time = datetime.now()
        
        ilincs_file = "results/ilincs/ilincs_results.csv"
        
        if Path(ilincs_file).exists():
            try:
                ilincs_df = pd.read_csv(ilincs_file)
                
                required_cols = ['compound_name', 'connectivity_score']
                missing_cols = [col for col in required_cols if col not in ilincs_df.columns]
                
                if not missing_cols:
                    n_compounds = len(ilincs_df)
                    strong_connections = len(ilincs_df[abs(ilincs_df['connectivity_score']) > 0.7])
                    
                    if n_compounds > 0:
                        self._add_result('ilincs', 'connectivity_analysis', 'PASS',
                                       f"iLINCS analysis completed: {n_compounds} compounds, {strong_connections} strong connections",
                                       {'compounds': n_compounds, 'strong_connections': strong_connections}, 0.0)
                    else:
                        self._add_result('ilincs', 'connectivity_analysis', 'FAIL',
                                       "No compounds found in iLINCS results", {}, 0.0)
                else:
                    self._add_result('ilincs', 'connectivity_analysis', 'FAIL',
                                   f"Missing columns in iLINCS results: {missing_cols}",
                                   {'missing_columns': missing_cols}, 0.0)
                    
            except Exception as e:
                self._add_result('ilincs', 'connectivity_analysis', 'FAIL',
                               f"Could not validate iLINCS results: {str(e)}", {}, 0.0)
        else:
            self._add_result('ilincs', 'connectivity_analysis', 'WARNING',
                           "iLINCS results file not found (may use mock data)", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_drugbank(self):
        """Validate DrugBank parsing results"""
        start_time = datetime.now()
        
        drugbank_file = "results/drugbank/drugbank_parsed.csv"
        
        if Path(drugbank_file).exists():
            try:
                drugbank_df = pd.read_csv(drugbank_file)
                
                n_drugs = len(drugbank_df)
                
                if n_drugs > 0:
                    self._add_result('drugbank', 'drug_target_parsing', 'PASS',
                                   f"DrugBank parsing completed: {n_drugs} drug-target associations",
                                   {'drug_targets': n_drugs}, 0.0)
                else:
                    self._add_result('drugbank', 'drug_target_parsing', 'FAIL',
                                   "No drug-target associations found", {}, 0.0)
                    
            except Exception as e:
                self._add_result('drugbank', 'drug_target_parsing', 'FAIL',
                               f"Could not validate DrugBank results: {str(e)}", {}, 0.0)
        else:
            self._add_result('drugbank', 'drug_target_parsing', 'WARNING',
                           "DrugBank results file not found (may use mock data)", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_admet(self):
        """Validate ADMET prediction results"""
        start_time = datetime.now()
        
        admet_file = "results/admet/admet_predictions.csv"
        
        if Path(admet_file).exists():
            try:
                admet_df = pd.read_csv(admet_file)
                
                n_compounds = len(admet_df)
                
                if n_compounds > 0:
                    self._add_result('admet', 'property_prediction', 'PASS',
                                   f"ADMET predictions completed: {n_compounds} compounds",
                                   {'compounds': n_compounds}, 0.0)
                else:
                    self._add_result('admet', 'property_prediction', 'FAIL',
                                   "No ADMET predictions found", {}, 0.0)
                    
            except Exception as e:
                self._add_result('admet', 'property_prediction', 'FAIL',
                               f"Could not validate ADMET results: {str(e)}", {}, 0.0)
        else:
            self._add_result('admet', 'property_prediction', 'WARNING',
                           "ADMET results file not found (may use mock data)", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_prioritization(self):
        """Validate drug prioritization results"""
        start_time = datetime.now()
        
        prioritization_files = [
            "results/prioritization/drug_prioritization_complete.csv",
            "results/prioritization/top_drug_candidates.csv",
            "results/prioritization/prioritization_summary.json"
        ]
        
        existing_files = [f for f in prioritization_files if Path(f).exists()]
        
        if len(existing_files) >= 1:
            try:
                if Path("results/prioritization/top_drug_candidates.csv").exists():
                    candidates_df = pd.read_csv("results/prioritization/top_drug_candidates.csv")
                    
                    n_candidates = len(candidates_df)
                    
                    if n_candidates > 0:
                        top_score = candidates_df['composite_score'].iloc[0] if 'composite_score' in candidates_df.columns else 'N/A'
                        
                        self._add_result('prioritization', 'drug_ranking', 'PASS',
                                       f"Drug prioritization completed: {n_candidates} candidates, top score: {top_score}",
                                       {'candidates': n_candidates, 'top_score': top_score}, 0.0)
                    else:
                        self._add_result('prioritization', 'drug_ranking', 'FAIL',
                                       "No drug candidates found", {}, 0.0)
                else:
                    self._add_result('prioritization', 'drug_ranking', 'WARNING',
                                   f"Prioritization files found but candidates not validated: {existing_files}",
                                   {'existing_files': existing_files}, 0.0)
                    
            except Exception as e:
                self._add_result('prioritization', 'drug_ranking', 'FAIL',
                               f"Could not validate prioritization results: {str(e)}", {}, 0.0)
        else:
            self._add_result('prioritization', 'drug_ranking', 'FAIL',
                           "No prioritization result files found", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_novelty(self):
        """Validate novelty analysis results"""
        start_time = datetime.now()
        
        novelty_files = [
            "results/novelty/compound_novelty_scores.csv",
            "results/novelty/novelty_summary.json"
        ]
        
        existing_files = [f for f in novelty_files if Path(f).exists()]
        
        if len(existing_files) >= 1:
            try:
                if Path("results/novelty/compound_novelty_scores.csv").exists():
                    novelty_df = pd.read_csv("results/novelty/compound_novelty_scores.csv")
                    
                    n_compounds = len(novelty_df)
                    high_novelty = len(novelty_df[novelty_df['novelty_score'] >= 0.8]) if 'novelty_score' in novelty_df.columns else 0
                    
                    if n_compounds > 0:
                        self._add_result('novelty', 'literature_analysis', 'PASS',
                                       f"Novelty analysis completed: {n_compounds} compounds, {high_novelty} high-novelty",
                                       {'compounds': n_compounds, 'high_novelty': high_novelty}, 0.0)
                    else:
                        self._add_result('novelty', 'literature_analysis', 'FAIL',
                                       "No compounds in novelty analysis", {}, 0.0)
                else:
                    self._add_result('novelty', 'literature_analysis', 'WARNING',
                                   f"Novelty files found but scores not validated: {existing_files}",
                                   {'existing_files': existing_files}, 0.0)
                    
            except Exception as e:
                self._add_result('novelty', 'literature_analysis', 'FAIL',
                               f"Could not validate novelty results: {str(e)}", {}, 0.0)
        else:
            self._add_result('novelty', 'literature_analysis', 'WARNING',
                           "Novelty analysis files not found (analysis may not have run)", {}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def validate_integration(self):
        """Validate pipeline integration and consistency"""
        start_time = datetime.now()
        
        # Check for consistent sample IDs across components
        try:
            sample_ids = {}
            
            # Get sample IDs from units file
            if Path("workflow/units.tsv").exists():
                units_df = pd.read_csv("workflow/units.tsv", sep='\t')
                sample_ids['units'] = set(units_df['sample_id'].tolist())
            
            # Get sample IDs from DESeq2 counts
            if Path("results/deseq2/counts_matrix.csv").exists():
                counts_df = pd.read_csv("results/deseq2/counts_matrix.csv")
                sample_ids['deseq2'] = set(counts_df.columns[1:])  # Skip gene_id column
            
            # Check consistency
            if len(sample_ids) >= 2:
                all_samples = list(sample_ids.values())
                consistent = all(samples == all_samples[0] for samples in all_samples)
                
                if consistent:
                    self._add_result('integration', 'sample_consistency', 'PASS',
                                   f"Sample IDs consistent across components: {len(all_samples[0])} samples",
                                   {'sample_count': len(all_samples[0])}, 0.0)
                else:
                    self._add_result('integration', 'sample_consistency', 'WARNING',
                                   "Sample IDs inconsistent across components",
                                   {'components': list(sample_ids.keys())}, 0.0)
            else:
                self._add_result('integration', 'sample_consistency', 'WARNING',
                               "Insufficient data to check sample consistency", {}, 0.0)
                
        except Exception as e:
            self._add_result('integration', 'sample_consistency', 'FAIL',
                           f"Could not validate integration: {str(e)}", {}, 0.0)
        
        # Check data flow integrity
        expected_flow = [
            ("workflow/units.tsv", "Sample metadata"),
            ("results/deseq2/de_full.csv", "Differential expression"),
            ("results/signatures/cmap_query_signature.csv", "Gene signatures"),
            ("results/prioritization/top_drug_candidates.csv", "Drug candidates")
        ]
        
        flow_intact = True
        missing_flow_files = []
        
        for file_path, description in expected_flow:
            if not Path(file_path).exists():
                flow_intact = False
                missing_flow_files.append((file_path, description))
        
        if flow_intact:
            self._add_result('integration', 'data_flow', 'PASS',
                           "Data flow integrity maintained",
                           {'flow_components': len(expected_flow)}, 0.0)
        else:
            self._add_result('integration', 'data_flow', 'WARNING',
                           f"Data flow interrupted: {len(missing_flow_files)} missing components",
                           {'missing': missing_flow_files}, 0.0)
        
        execution_time = (datetime.now() - start_time).total_seconds()
    
    def _generate_validation_summary(self) -> Dict[str, Any]:
        """Generate validation summary"""
        total_tests = len(self.validation_results)
        passed_tests = len([r for r in self.validation_results if r.status == 'PASS'])
        failed_tests = len([r for r in self.validation_results if r.status == 'FAIL'])
        warning_tests = len([r for r in self.validation_results if r.status == 'WARNING'])
        skipped_tests = len([r for r in self.validation_results if r.status == 'SKIP'])
        
        # Calculate success rate
        success_rate = passed_tests / total_tests if total_tests > 0 else 0.0
        
        # Determine overall status
        if failed_tests == 0 and warning_tests == 0:
            overall_status = 'PASS'
        elif failed_tests == 0:
            overall_status = 'PASS_WITH_WARNINGS'
        elif failed_tests <= total_tests * 0.2:  # Less than 20% failures
            overall_status = 'PARTIAL_PASS'
        else:
            overall_status = 'FAIL'
        
        # Group results by component
        results_by_component = {}
        for result in self.validation_results:
            if result.component not in results_by_component:
                results_by_component[result.component] = []
            results_by_component[result.component].append({
                'test_name': result.test_name,
                'status': result.status,
                'message': result.message,
                'execution_time': result.execution_time
            })
        
        summary = {
            'validation_timestamp': datetime.now().isoformat(),
            'overall_status': overall_status,
            'success_rate': success_rate,
            'statistics': {
                'total_tests': total_tests,
                'passed': passed_tests,
                'failed': failed_tests,
                'warnings': warning_tests,
                'skipped': skipped_tests
            },
            'results_by_component': results_by_component,
            'critical_failures': [
                {
                    'component': r.component,
                    'test': r.test_name,
                    'message': r.message
                }
                for r in self.validation_results if r.status == 'FAIL'
            ],
            'recommendations': self._generate_recommendations()
        }
        
        return summary
    
    def _generate_recommendations(self) -> List[str]:
        """Generate recommendations based on validation results"""
        recommendations = []
        
        failed_components = set(r.component for r in self.validation_results if r.status == 'FAIL')
        warning_components = set(r.component for r in self.validation_results if r.status == 'WARNING')
        
        if 'environment' in failed_components:
            recommendations.append("Fix environment issues before proceeding with analysis")
        
        if 'data_download' in failed_components:
            recommendations.append("Resolve data download issues - check network connectivity and file permissions")
        
        if 'deseq2' in failed_components:
            recommendations.append("Review DESeq2 analysis - check input data quality and parameters")
        
        if 'prioritization' in failed_components:
            recommendations.append("Drug prioritization failed - verify all input components are available")
        
        if len(warning_components) > 3:
            recommendations.append("Multiple warnings detected - review component outputs for quality issues")
        
        if not failed_components and not warning_components:
            recommendations.append("All validations passed - pipeline is ready for production use")
        
        return recommendations
    
    def _export_validation_results(self, summary: Dict[str, Any]):
        """Export validation results"""
        self.logger.info("Exporting validation results")
        
        # Create output directory
        Path("results/validation").mkdir(parents=True, exist_ok=True)
        
        # Export summary
        with open("results/validation/validation_summary.json", 'w') as f:
            json.dump(summary, f, indent=2)
        
        # Export detailed results
        detailed_results = []
        for result in self.validation_results:
            detailed_results.append({
                'component': result.component,
                'test_name': result.test_name,
                'status': result.status,
                'message': result.message,
                'details': result.details,
                'execution_time': result.execution_time
            })
        
        results_df = pd.DataFrame(detailed_results)
        results_df.to_csv("results/validation/detailed_results.csv", index=False)
        
        # Create visualization
        self._create_validation_visualization(summary)
        
        # Create report
        self._create_validation_report(summary)
        
        self.logger.info("Validation results exported to results/validation/")
    
    def _create_validation_visualization(self, summary: Dict[str, Any]):
        """Create validation visualization"""
        try:
            fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15, 12))
            
            # 1. Overall statistics pie chart
            stats = summary['statistics']
            labels = ['Passed', 'Failed', 'Warnings', 'Skipped']
            sizes = [stats['passed'], stats['failed'], stats['warnings'], stats['skipped']]
            colors = ['green', 'red', 'orange', 'gray']
            
            ax1.pie([s for s in sizes if s > 0], 
                   labels=[l for l, s in zip(labels, sizes) if s > 0],
                   colors=[c for c, s in zip(colors, sizes) if s > 0],
                   autopct='%1.1f%%', startangle=90)
            ax1.set_title('Validation Test Results')
            
            # 2. Results by component
            components = list(summary['results_by_component'].keys())
            component_stats = []
            
            for comp in components:
                comp_results = summary['results_by_component'][comp]
                pass_count = len([r for r in comp_results if r['status'] == 'PASS'])
                fail_count = len([r for r in comp_results if r['status'] == 'FAIL'])
                warn_count = len([r for r in comp_results if r['status'] == 'WARNING'])
                
                component_stats.append({
                    'component': comp,
                    'passed': pass_count,
                    'failed': fail_count,
                    'warnings': warn_count
                })
            
            comp_df = pd.DataFrame(component_stats)
            comp_df.set_index('component')[['passed', 'failed', 'warnings']].plot(
                kind='bar', stacked=True, ax=ax2, color=['green', 'red', 'orange']
            )
            ax2.set_title('Results by Component')
            ax2.set_xlabel('Component')
            ax2.set_ylabel('Number of Tests')
            ax2.tick_params(axis='x', rotation=45)
            
            # 3. Success rate by component
            success_rates = []
            for comp_stat in component_stats:
                total = comp_stat['passed'] + comp_stat['failed'] + comp_stat['warnings']
                success_rate = comp_stat['passed'] / total if total > 0 else 0
                success_rates.append(success_rate)
            
            ax3.bar(components, success_rates, color='skyblue', alpha=0.7)
            ax3.set_title('Success Rate by Component')
            ax3.set_xlabel('Component')
            ax3.set_ylabel('Success Rate')
            ax3.set_ylim(0, 1)
            ax3.tick_params(axis='x', rotation=45)
            
            # 4. Timeline of validation
            ax4.text(0.1, 0.9, f"Overall Status: {summary['overall_status']}", 
                    transform=ax4.transAxes, fontsize=14, fontweight='bold')
            ax4.text(0.1, 0.8, f"Success Rate: {summary['success_rate']:.1%}", 
                    transform=ax4.transAxes, fontsize=12)
            ax4.text(0.1, 0.7, f"Total Tests: {stats['total_tests']}", 
                    transform=ax4.transAxes, fontsize=12)
            ax4.text(0.1, 0.6, f"Critical Failures: {len(summary['critical_failures'])}", 
                    transform=ax4.transAxes, fontsize=12)
            ax4.text(0.1, 0.4, "Top Recommendations:", 
                    transform=ax4.transAxes, fontsize=12, fontweight='bold')
            
            for i, rec in enumerate(summary['recommendations'][:3]):
                ax4.text(0.1, 0.3-i*0.1, f"• {rec[:60]}...", 
                        transform=ax4.transAxes, fontsize=10)
            
            ax4.set_xlim(0, 1)
            ax4.set_ylim(0, 1)
            ax4.axis('off')
            ax4.set_title('Validation Summary')
            
            plt.tight_layout()
            plt.savefig('results/validation/validation_dashboard.png', dpi=300, bbox_inches='tight')
            plt.close()
            
        except Exception as e:
            self.logger.warning(f"Could not create validation visualization: {str(e)}")
    
    def _create_validation_report(self, summary: Dict[str, Any]):
        """Create validation report"""
        report_content = [
            "# Pipeline Validation Report",
            "",
            f"**Generated:** {summary['validation_timestamp']}",
            f"**Overall Status:** {summary['overall_status']}",
            f"**Success Rate:** {summary['success_rate']:.1%}",
            "",
            "## Summary Statistics",
            "",
            f"- Total Tests: {summary['statistics']['total_tests']}",
            f"- Passed: {summary['statistics']['passed']}",
            f"- Failed: {summary['statistics']['failed']}",
            f"- Warnings: {summary['statistics']['warnings']}",
            f"- Skipped: {summary['statistics']['skipped']}",
            "",
            "## Results by Component",
            ""
        ]
        
        for component, results in summary['results_by_component'].items():
            report_content.extend([
                f"### {component.title()}",
                ""
            ])
            
            for result in results:
                status_emoji = {
                    'PASS': '✅',
                    'FAIL': '❌',
                    'WARNING': '⚠️',
                    'SKIP': '⏭️'
                }.get(result['status'], '❓')
                
                report_content.append(f"- {status_emoji} **{result['test_name']}**: {result['message']}")
            
            report_content.append("")
        
        if summary['critical_failures']:
            report_content.extend([
                "## Critical Failures",
                ""
            ])
            
            for failure in summary['critical_failures']:
                report_content.append(f"- **{failure['component']}.{failure['test']}**: {failure['message']}")
            
            report_content.append("")
        
        if summary['recommendations']:
            report_content.extend([
                "## Recommendations",
                ""
            ])
            
            for rec in summary['recommendations']:
                report_content.append(f"- {rec}")
        
        # Write report
        with open("results/validation/validation_report.md", 'w') as f:
            f.write('\n'.join(report_content))


def main():
    """Main execution function"""
    # Initialize validator
    validator = PipelineValidator()
    
    # Run validation
    summary = validator.run_validation()
    
    # Print summary
    print(f"\n{'='*60}")
    print("PIPELINE VALIDATION SUMMARY")
    print(f"{'='*60}")
    print(f"Overall Status: {summary['overall_status']}")
    print(f"Success Rate: {summary['success_rate']:.1%}")
    print(f"Tests: {summary['statistics']['passed']} passed, "
          f"{summary['statistics']['failed']} failed, "
          f"{summary['statistics']['warnings']} warnings")
    
    if summary['critical_failures']:
        print(f"\nCritical Failures:")
        for failure in summary['critical_failures'][:5]:
            print(f"  - {failure['component']}: {failure['message']}")
    
    if summary['recommendations']:
        print(f"\nTop Recommendations:")
        for rec in summary['recommendations'][:3]:
            print(f"  - {rec}")
    
    print(f"\nDetailed results saved to: results/validation/")
    
    # Exit with appropriate code
    if summary['overall_status'] in ['PASS', 'PASS_WITH_WARNINGS']:
        sys.exit(0)
    else:
        sys.exit(1)


if __name__ == "__main__":
    main()