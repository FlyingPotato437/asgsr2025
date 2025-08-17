#!/usr/bin/env python3
"""
Investigate Issues with iLINCS Connectivity Results
Check p-values, connectivity scores, and compound authenticity
"""

import pandas as pd
import numpy as np
from pathlib import Path
import logging

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class ConnectivityInvestigator:
    """Investigate potential issues with connectivity results"""
    
    def __init__(self):
        self.base_dir = Path(__file__).parent
        self.results_dir = self.base_dir / "results" / "connectivity"
        
    def load_connectivity_data(self):
        """Load connectivity data for investigation"""
        logger.info("Loading connectivity data for investigation...")
        
        # Load candidates file
        candidates_file = self.results_dir / "real_ilincs_candidates.csv"
        if candidates_file.exists():
            self.candidates = pd.read_csv(candidates_file)
            logger.info(f"Loaded {len(self.candidates)} candidates")
        else:
            logger.error(f"Candidates file not found: {candidates_file}")
            return False
        
        # Load detailed results
        detailed_file = self.results_dir / "real_ilincs_ranked_LIB_5.csv"
        if detailed_file.exists():
            self.detailed = pd.read_csv(detailed_file)
            logger.info(f"Loaded {len(self.detailed)} detailed results")
        else:
            logger.error(f"Detailed file not found: {detailed_file}")
            return False
        
        return True
    
    def investigate_p_values(self):
        """Investigate suspicious p-values"""
        logger.info("🔍 Investigating p-values...")
        
        print(f"\n🧮 P-VALUE ANALYSIS:")
        print(f"="*50)
        
        if 'best_p' in self.candidates.columns:
            p_values = self.candidates['best_p'].values
            
            print(f"📊 P-value statistics:")
            print(f"   • Count: {len(p_values)}")
            print(f"   • Min: {p_values.min():.2e}")
            print(f"   • Max: {p_values.max():.2e}")
            print(f"   • Mean: {p_values.mean():.2e}")
            print(f"   • Median: {np.median(p_values):.2e}")
            
            # Check distribution
            very_small = (p_values < 1e-15).sum()
            small = (p_values < 1e-10).sum()
            moderate = (p_values < 1e-5).sum()
            
            print(f"\n📈 P-value distribution:")
            print(f"   • Very small (< 1e-15): {very_small}/{len(p_values)} ({very_small/len(p_values)*100:.1f}%)")
            print(f"   • Small (< 1e-10): {small}/{len(p_values)} ({small/len(p_values)*100:.1f}%)")
            print(f"   • Moderate (< 1e-5): {moderate}/{len(p_values)} ({moderate/len(p_values)*100:.1f}%)")
            
            # Red flags
            print(f"\n🚨 RED FLAGS:")
            if very_small > len(p_values) * 0.8:
                print(f"   ❌ TOO MANY EXTREMELY SMALL P-VALUES")
                print(f"      {very_small} out of {len(p_values)} compounds have p < 1e-15")
                print(f"      This suggests possible statistical inflation or data issues")
            
            if p_values.min() < 1e-50:
                print(f"   ❌ UNREALISTICALLY SMALL P-VALUES")
                print(f"      Minimum p-value: {p_values.min():.2e}")
                print(f"      This is computationally suspicious")
            
            if (p_values == p_values[0]).sum() > 1:
                print(f"   ❌ IDENTICAL P-VALUES")
                print(f"      Multiple compounds have identical p-values")
        
        # Check detailed p-values
        if 'pValue' in self.detailed.columns:
            detailed_p = self.detailed['pValue'].values
            
            print(f"\n📋 Detailed results p-values:")
            print(f"   • Count: {len(detailed_p)}")
            print(f"   • Range: {detailed_p.min():.2e} to {detailed_p.max():.2e}")
            
            # Check if they match candidates
            if len(self.candidates) > 0:
                top_detailed_p = detailed_p[0]
                top_candidate_p = self.candidates['best_p'].iloc[0]
                
                if abs(top_detailed_p - top_candidate_p) < 1e-20:
                    print(f"   ✅ P-values match between files")
                else:
                    print(f"   ❌ P-value mismatch: {top_detailed_p:.2e} vs {top_candidate_p:.2e}")
    
    def investigate_connectivity_scores(self):
        """Investigate connectivity scores"""
        logger.info("🔍 Investigating connectivity scores...")
        
        print(f"\n📊 CONNECTIVITY SCORE ANALYSIS:")
        print(f"="*50)
        
        if 'min_similarity' in self.candidates.columns:
            conn_scores = self.candidates['min_similarity'].values
            
            print(f"📈 Connectivity statistics:")
            print(f"   • Count: {len(conn_scores)}")
            print(f"   • Range: [{conn_scores.min():.3f}, {conn_scores.max():.3f}]")
            print(f"   • Mean: {conn_scores.mean():.3f}")
            print(f"   • Std: {conn_scores.std():.3f}")
            
            # Check if all negative (reversal pattern)
            negative_count = (conn_scores < 0).sum()
            print(f"   • Negative scores: {negative_count}/{len(conn_scores)} ({negative_count/len(conn_scores)*100:.1f}%)")
            
            # Check magnitude distribution
            strong_reversal = (conn_scores < -0.3).sum()
            moderate_reversal = (conn_scores < -0.2).sum()
            weak_reversal = (conn_scores < -0.1).sum()
            
            print(f"\n📊 Reversal strength:")
            print(f"   • Strong (< -0.3): {strong_reversal}")
            print(f"   • Moderate (< -0.2): {moderate_reversal}")
            print(f"   • Weak (< -0.1): {weak_reversal}")
            
            # Red flags for connectivity
            print(f"\n🚨 CONNECTIVITY RED FLAGS:")
            if negative_count == len(conn_scores):
                print(f"   ⚠️  ALL SCORES NEGATIVE")
                print(f"      100% negative connectivity is unusual")
                print(f"      Expected: mix of positive and negative")
            
            if conn_scores.std() < 0.02:
                print(f"   ⚠️  LOW VARIABILITY")
                print(f"      Standard deviation: {conn_scores.std():.4f}")
                print(f"      Scores are very similar - may indicate processing issue")
            
            if abs(conn_scores.mean() + 0.2) < 0.01:
                print(f"   ⚠️  SUSPICIOUSLY CENTERED")
                print(f"      Mean: {conn_scores.mean():.3f}")
                print(f"      All scores cluster around -0.2")
    
    def investigate_compound_authenticity(self):
        """Investigate if compounds are real FDA drugs"""
        logger.info("🔍 Investigating compound authenticity...")
        
        print(f"\n💊 COMPOUND AUTHENTICITY ANALYSIS:")
        print(f"="*50)
        
        # Known FDA drugs from the list
        known_fda_drugs = {
            'Glyburide': 'FDA-approved diabetes drug',
            'BMS-299897': 'Experimental γ-secretase inhibitor', 
            'TGX 221': 'Research PI3K inhibitor',
            'Bucladesine': 'Research cAMP analog',
            'NVP-AUY922': 'Experimental HSP90 inhibitor'
        }
        
        # Research compounds (likely not FDA approved)
        research_codes = [
            'ST005177', 'SJ 172550', '15332-10-2', 'BRD-K95021846',
            'MAYBRIDGE4_002839', 'BRD-K72381041', 'Bis-Tyrphostin',
            'BRD-A81936046', 'WHI-P97', 'MLS004342442', 'MLS000107177',
            'MLS-0437136.0001', 'MLS001178727', 'Andreson'
        ]
        
        print(f"🔍 Top 10 compounds analysis:")
        top_10 = self.candidates.head(10)
        
        fda_approved_count = 0
        research_compound_count = 0
        
        for i, row in top_10.iterrows():
            compound = row['compound']
            connectivity = row['min_similarity']
            p_value = row['best_p']
            
            if compound in known_fda_drugs:
                status = f"✅ {known_fda_drugs[compound]}"
                fda_approved_count += 1
            elif compound in research_codes:
                status = "🧪 Research compound (not FDA approved)"
                research_compound_count += 1
            else:
                status = "❓ Unknown status"
            
            print(f"   {i+1}. {compound}")
            print(f"      Status: {status}")
            print(f"      Connectivity: {connectivity:.3f}")
            print(f"      P-value: {p_value:.2e}")
            print()
        
        print(f"📊 Summary of top 10:")
        print(f"   • FDA-approved drugs: {fda_approved_count}/10")
        print(f"   • Research compounds: {research_compound_count}/10")
        print(f"   • Unknown: {10 - fda_approved_count - research_compound_count}/10")
        
        # Major red flag
        if research_compound_count > fda_approved_count:
            print(f"\n🚨 MAJOR RED FLAG:")
            print(f"   ❌ MORE RESEARCH COMPOUNDS THAN FDA DRUGS")
            print(f"   This suggests the pipeline is not properly filtering for")
            print(f"   FDA-approved drugs suitable for repurposing")
    
    def investigate_cell_line_coverage(self):
        """Investigate cell line coverage"""
        logger.info("🔍 Investigating cell line coverage...")
        
        print(f"\n🧪 CELL LINE COVERAGE ANALYSIS:")
        print(f"="*50)
        
        if 'cell_lines' in self.candidates.columns:
            # Parse cell lines (they're stored as string representations of lists)
            all_cell_lines = []
            single_cell_line_count = 0
            
            for cell_line_str in self.candidates['cell_lines']:
                try:
                    # Convert string representation to actual list
                    cell_lines = eval(cell_line_str) if isinstance(cell_line_str, str) else cell_line_str
                    if isinstance(cell_lines, list):
                        all_cell_lines.extend(cell_lines)
                        if len(cell_lines) == 1:
                            single_cell_line_count += 1
                except:
                    pass
            
            # Count occurrences
            from collections import Counter
            cell_line_counts = Counter(all_cell_lines)
            
            print(f"📊 Cell line distribution:")
            for cell_line, count in cell_line_counts.most_common(10):
                print(f"   • {cell_line}: {count} compounds")
            
            print(f"\n🔍 Coverage analysis:")
            print(f"   • Unique cell lines: {len(cell_line_counts)}")
            print(f"   • Compounds with single cell line: {single_cell_line_count}/{len(self.candidates)}")
            
            # Red flag for low coverage
            if single_cell_line_count > len(self.candidates) * 0.8:
                print(f"\n🚨 RED FLAG:")
                print(f"   ❌ TOO MANY SINGLE CELL LINE HITS")
                print(f"   {single_cell_line_count} out of {len(self.candidates)} compounds")
                print(f"   tested in only one cell line")
                print(f"   This reduces confidence in generalizability")
    
    def generate_assessment(self):
        """Generate overall assessment of results quality"""
        logger.info("Generating overall assessment...")
        
        print(f"\n🎯 OVERALL ASSESSMENT:")
        print(f"="*60)
        
        issues = []
        
        # Check p-values
        if hasattr(self, 'candidates'):
            p_values = self.candidates['best_p'].values
            very_small_p = (p_values < 1e-15).sum()
            
            if very_small_p > len(p_values) * 0.8:
                issues.append("Extremely small p-values suggest statistical inflation")
            
            if p_values.min() < 1e-50:
                issues.append("Unrealistically small minimum p-value")
        
        # Check connectivity scores
        if hasattr(self, 'candidates'):
            conn_scores = self.candidates['min_similarity'].values
            
            if (conn_scores < 0).sum() == len(conn_scores):
                issues.append("100% negative connectivity is suspicious")
            
            if conn_scores.std() < 0.02:
                issues.append("Very low connectivity score variability")
        
        # Assessment
        if len(issues) == 0:
            print(f"✅ RESULTS APPEAR VALID")
            print(f"   No major statistical red flags detected")
        else:
            print(f"⚠️  RESULTS HAVE ISSUES:")
            for i, issue in enumerate(issues, 1):
                print(f"   {i}. {issue}")
        
        print(f"\n💡 RECOMMENDATIONS:")
        print(f"   1. Verify iLINCS query parameters and signature quality")
        print(f"   2. Check for proper multiple testing correction")
        print(f"   3. Focus on FDA-approved drugs (Glyburide, etc.)")
        print(f"   4. Validate connectivity scores in multiple cell lines")
        print(f"   5. Consider effect sizes over p-values")
    
    def run_investigation(self):
        """Run complete investigation"""
        print(f"🔍 INVESTIGATING iLINCS CONNECTIVITY RESULTS")
        print(f"="*60)
        
        if not self.load_connectivity_data():
            print(f"❌ Could not load connectivity data")
            return
        
        try:
            self.investigate_p_values()
            self.investigate_connectivity_scores()
            self.investigate_compound_authenticity()
            self.investigate_cell_line_coverage()
            self.generate_assessment()
            
            print(f"\n✅ INVESTIGATION COMPLETE")
            print(f"="*60)
            
        except Exception as e:
            logger.error(f"Investigation failed: {e}")
            print(f"❌ Investigation failed: {e}")

if __name__ == "__main__":
    investigator = ConnectivityInvestigator()
    investigator.run_investigation()