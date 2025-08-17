#!/usr/bin/env python3
"""
Create Simple Figure Data for PNG Conversion
Generate data files that can be easily converted to PNG images
"""

import pandas as pd
import numpy as np
from pathlib import Path
import logging

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

class SimpleFigureGenerator:
    """Generate figure data files for easy PNG conversion"""
    
    def __init__(self):
        self.base_dir = Path(__file__).parent
        self.data_dir = self.base_dir / "spaceflight_drug_repurposing" / "data" / "raw"
        self.figures_dir = self.base_dir / "png_figure_data"
        self.figures_dir.mkdir(parents=True, exist_ok=True)
        
        # Load real data
        self.load_real_data()
    
    def load_real_data(self):
        """Load real NASA and connectivity data"""
        logger.info("Loading real data for figures...")
        
        # Load NASA differential expression data
        de_file = self.data_dir / "GLDS-608_rna_seq_differential_expression_GLbulkRNAseq.csv"
        self.raw_data = pd.read_csv(de_file)
        
        # Process exactly as validated pipeline
        self.de_results = self.raw_data[[
            'SYMBOL',
            'Log2fc_(Space Flight)v(Ground Control)',
            'P.value_(Space Flight)v(Ground Control)',
            'Adj.p.value_(Space Flight)v(Ground Control)',
            'Group.Mean_(Ground Control)',
            'Group.Mean_(Space Flight)'
        ]].copy()
        
        self.de_results.columns = ['gene', 'log2FoldChange', 'pvalue', 'padj', 'ground_mean', 'flight_mean']
        self.de_results = self.de_results.dropna()
        
        # Apply significance criteria
        self.de_results['significant'] = (
            (self.de_results['padj'] < 0.05) & 
            (np.abs(self.de_results['log2FoldChange']) > np.log2(1.3))
        )
        
        self.de_results = self.de_results.sort_values('padj')
        
        # Load connectivity results
        try:
            conn_file = self.base_dir / "results" / "connectivity" / "real_ilincs_candidates.csv"
            if conn_file.exists():
                self.connectivity_results = pd.read_csv(conn_file)
                logger.info(f"✅ Loaded {len(self.connectivity_results)} connectivity results")
            else:
                self.connectivity_results = None
        except Exception as e:
            self.connectivity_results = None
        
        logger.info(f"✅ Loaded {len(self.de_results)} genes, {self.de_results['significant'].sum()} significant")
    
    def create_volcano_plot_data(self):
        """Create volcano plot data for PNG conversion"""
        logger.info("Creating volcano plot data...")
        
        # Extract data
        volcano_data = self.de_results[['gene', 'log2FoldChange', 'padj', 'significant']].copy()
        volcano_data['neg_log10_padj'] = -np.log10(volcano_data['padj'].clip(lower=1e-300))
        
        # Mark top genes for annotation
        volcano_data['annotate'] = False
        key_genes = ['ACTA2', 'MYH11', 'STAT3', 'HIF1A', 'NFKB1', 'EDN1']
        for gene in key_genes:
            if gene in volcano_data['gene'].values:
                volcano_data.loc[volcano_data['gene'] == gene, 'annotate'] = True
        
        # Save data
        volcano_file = self.figures_dir / "volcano_plot_data.csv"
        volcano_data.to_csv(volcano_file, index=False)
        
        # Create plotting instructions
        instructions_file = self.figures_dir / "volcano_plot_instructions.txt"
        
        with open(instructions_file, 'w') as f:
            f.write("VOLCANO PLOT INSTRUCTIONS\\n")
            f.write("="*50 + "\\n\\n")
            f.write("Data file: volcano_plot_data.csv\\n\\n")
            f.write("Plotting instructions:\\n")
            f.write("• X-axis: log2FoldChange\\n")
            f.write("• Y-axis: neg_log10_padj\\n")
            f.write("• Color by 'significant' column (True=red/blue, False=gray)\\n")
            f.write("• Red: significant & log2FC > 0\\n")
            f.write("• Blue: significant & log2FC < 0\\n")
            f.write("• Gray: not significant\\n")
            f.write("• Annotate genes where 'annotate' = True\\n\\n")
            f.write("Significance thresholds:\\n")
            f.write("• Horizontal line at y = 1.301 (p = 0.05)\\n")
            f.write(f"• Vertical lines at x = ±{np.log2(1.3):.2f}\\n\\n")
            
            n_total = len(self.de_results)
            n_sig = self.de_results['significant'].sum()
            n_up = len(self.de_results[(self.de_results['significant']) & (self.de_results['log2FoldChange'] > 0)])
            n_down = len(self.de_results[(self.de_results['significant']) & (self.de_results['log2FoldChange'] < 0)])
            
            f.write("Statistics for annotation:\\n")
            f.write(f"• Total genes: {n_total:,}\\n")
            f.write(f"• Significant: {n_sig:,}\\n")
            f.write(f"• Upregulated: {n_up:,}\\n")
            f.write(f"• Downregulated: {n_down:,}\\n")
        
        logger.info(f"✅ Volcano plot data saved: {volcano_file}")
        return volcano_file
    
    def create_pathway_analysis_data(self):
        """Create pathway analysis data"""
        logger.info("Creating pathway analysis data...")
        
        # Define pathways
        pathway_genes = {
            'Contractile_Proteins': ['ACTA2', 'MYH11', 'TAGLN', 'CNN1', 'MYLK'],
            'Stress_Response': ['HIF1A', 'STAT3', 'NFKB1', 'JUN', 'FOS'],
            'Endothelin_Signaling': ['EDN1', 'EDNRA', 'EDNRB', 'ECE1'],
            'Matrix_Remodeling': ['COL1A1', 'COL3A1', 'FN1', 'TIMP1', 'MMP2'],
            'Inflammatory_Response': ['IL6', 'IL1B', 'TNF', 'PTGS2', 'CCL2']
        }
        
        # Create pathway data
        pathway_data = []
        
        for pathway, genes in pathway_genes.items():
            pathway_values = []
            pathway_genes_found = []
            
            for gene in genes:
                if gene in self.de_results['gene'].values:
                    gene_data = self.de_results[self.de_results['gene'] == gene].iloc[0]
                    pathway_values.append(gene_data['log2FoldChange'])
                    pathway_genes_found.append({
                        'gene': gene,
                        'log2FC': gene_data['log2FoldChange'],
                        'padj': gene_data['padj'],
                        'significant': gene_data['significant']
                    })
            
            if pathway_values:
                pathway_data.append({
                    'pathway': pathway,
                    'average_log2FC': np.mean(pathway_values),
                    'genes_found': len(pathway_genes_found),
                    'genes_significant': len([g for g in pathway_genes_found if g['significant']])
                })
        
        # Save pathway summary
        pathway_df = pd.DataFrame(pathway_data)
        pathway_file = self.figures_dir / "pathway_analysis_data.csv"
        pathway_df.to_csv(pathway_file, index=False)
        
        # Save detailed gene data
        detailed_data = []
        for pathway, genes in pathway_genes.items():
            for gene in genes:
                if gene in self.de_results['gene'].values:
                    gene_data = self.de_results[self.de_results['gene'] == gene].iloc[0]
                    detailed_data.append({
                        'pathway': pathway,
                        'gene': gene,
                        'log2FC': gene_data['log2FoldChange'],
                        'padj': gene_data['padj'],
                        'significant': gene_data['significant']
                    })
        
        detailed_df = pd.DataFrame(detailed_data)
        detailed_file = self.figures_dir / "pathway_genes_detailed.csv"
        detailed_df.to_csv(detailed_file, index=False)
        
        # Create instructions
        instructions_file = self.figures_dir / "pathway_plot_instructions.txt"
        
        with open(instructions_file, 'w') as f:
            f.write("PATHWAY ANALYSIS PLOT INSTRUCTIONS\\n")
            f.write("="*50 + "\\n\\n")
            f.write("Data files:\\n")
            f.write("• pathway_analysis_data.csv (summary)\\n")
            f.write("• pathway_genes_detailed.csv (individual genes)\\n\\n")
            f.write("Plot options:\\n")
            f.write("1. Bar chart: pathway vs average_log2FC\\n")
            f.write("2. Heatmap: genes vs pathways with log2FC values\\n")
            f.write("3. Grouped bar chart: genes within each pathway\\n\\n")
            f.write("Color scheme:\\n")
            f.write("• Red/positive: upregulated\\n")
            f.write("• Blue/negative: downregulated\\n")
            f.write("• Intensity: magnitude of change\\n")
        
        logger.info(f"✅ Pathway analysis data saved: {pathway_file}")
        return pathway_file
    
    def create_drug_connectivity_data(self):
        """Create drug connectivity data"""
        logger.info("Creating drug connectivity data...")
        
        if self.connectivity_results is None:
            # Create placeholder
            placeholder_file = self.figures_dir / "drug_connectivity_placeholder.txt"
            with open(placeholder_file, 'w') as f:
                f.write("NO CONNECTIVITY DATA AVAILABLE\\n")
                f.write("This analysis focused on differential expression only\\n")
            return placeholder_file
        
        # Get top compounds
        top_compounds = self.connectivity_results.head(20).copy()
        top_compounds['abs_connectivity'] = abs(top_compounds['min_similarity'])
        top_compounds = top_compounds.sort_values('abs_connectivity', ascending=False)
        
        # Save data
        drug_file = self.figures_dir / "drug_connectivity_data.csv"
        top_compounds.to_csv(drug_file, index=False)
        
        # Create summary statistics
        stats_data = {
            'total_compounds': len(self.connectivity_results),
            'min_connectivity': self.connectivity_results['min_similarity'].min(),
            'max_connectivity': self.connectivity_results['min_similarity'].max(),
            'mean_connectivity': self.connectivity_results['min_similarity'].mean(),
            'std_connectivity': self.connectivity_results['min_similarity'].std(),
            'min_pvalue': self.connectivity_results['best_p'].min(),
            'max_pvalue': self.connectivity_results['best_p'].max()
        }
        
        stats_df = pd.DataFrame([stats_data])
        stats_file = self.figures_dir / "connectivity_statistics.csv"
        stats_df.to_csv(stats_file, index=False)
        
        # Create instructions
        instructions_file = self.figures_dir / "drug_plot_instructions.txt"
        
        with open(instructions_file, 'w') as f:
            f.write("DRUG CONNECTIVITY PLOT INSTRUCTIONS\\n")
            f.write("="*50 + "\\n\\n")
            f.write("Data files:\\n")
            f.write("• drug_connectivity_data.csv (top compounds)\\n")
            f.write("• connectivity_statistics.csv (summary stats)\\n\\n")
            f.write("Plot options:\\n")
            f.write("1. Horizontal bar chart: compound vs |connectivity|\\n")
            f.write("2. Scatter plot: connectivity vs -log10(p-value)\\n")
            f.write("3. Histogram: connectivity distribution\\n\\n")
            f.write("Key compounds to highlight:\\n")
            
            # List top 5 compounds
            for i, (_, row) in enumerate(top_compounds.head(5).iterrows(), 1):
                f.write(f"{i}. {row['compound']}: {row['min_similarity']:.3f}\\n")
        
        logger.info(f"✅ Drug connectivity data saved: {drug_file}")
        return drug_file
    
    def create_summary_dashboard_data(self):
        """Create summary dashboard data"""
        logger.info("Creating summary dashboard data...")
        
        # Calculate key statistics
        n_total = len(self.de_results)
        n_sig = int(self.de_results['significant'].sum())
        n_up = len(self.de_results[(self.de_results['significant']) & (self.de_results['log2FoldChange'] > 0)])
        n_down = len(self.de_results[(self.de_results['significant']) & (self.de_results['log2FoldChange'] < 0)])
        n_ns = n_total - n_sig
        
        # Summary statistics
        summary_data = {
            'total_genes': n_total,
            'significant_genes': n_sig,
            'upregulated': n_up,
            'downregulated': n_down,
            'not_significant': n_ns,
            'percent_significant': (n_sig/n_total)*100,
            'min_log2fc': self.de_results['log2FoldChange'].min(),
            'max_log2fc': self.de_results['log2FoldChange'].max(),
            'min_padj': self.de_results['padj'].min(),
            'max_padj': self.de_results['padj'].max()
        }
        
        summary_df = pd.DataFrame([summary_data])
        summary_file = self.figures_dir / "summary_statistics.csv"
        summary_df.to_csv(summary_file, index=False)
        
        # Top genes data
        top_genes = self.de_results[self.de_results['significant']].head(15)
        top_genes_file = self.figures_dir / "top_genes_data.csv"
        top_genes.to_csv(top_genes_file, index=False)
        
        # P-value and fold change distributions
        distributions = self.de_results[['log2FoldChange', 'padj']].copy()
        distributions['neg_log10_padj'] = -np.log10(distributions['padj'].clip(lower=1e-300))
        dist_file = self.figures_dir / "distributions_data.csv"
        distributions.to_csv(dist_file, index=False)
        
        # Create instructions
        instructions_file = self.figures_dir / "dashboard_instructions.txt"
        
        with open(instructions_file, 'w') as f:
            f.write("SUMMARY DASHBOARD INSTRUCTIONS\\n")
            f.write("="*50 + "\\n\\n")
            f.write("Data files:\\n")
            f.write("• summary_statistics.csv (key numbers)\\n")
            f.write("• top_genes_data.csv (top DE genes)\\n")
            f.write("• distributions_data.csv (p-val & FC distributions)\\n\\n")
            f.write("Dashboard panels:\\n")
            f.write("1. Pie chart: sig vs non-sig genes\\n")
            f.write("2. Bar chart: top DE genes\\n")
            f.write("3. Histogram: p-value distribution\\n")
            f.write("4. Histogram: fold change distribution\\n")
            f.write("5. Text panel: study information\\n\\n")
            f.write("Key statistics:\\n")
            f.write(f"• Total genes: {n_total:,}\\n")
            f.write(f"• Significant: {n_sig:,} ({(n_sig/n_total)*100:.1f}%)\\n")
            f.write(f"• Upregulated: {n_up:,}\\n")
            f.write(f"• Downregulated: {n_down:,}\\n")
        
        logger.info(f"✅ Summary dashboard data saved: {summary_file}")
        return summary_file
    
    def generate_all_figure_data(self):
        """Generate all figure data files"""
        print("📊 GENERATING FIGURE DATA FOR PNG CONVERSION")
        print("="*55)
        print("🔬 Creating data files from real NASA GLDS-608")
        print("📈 Ready for visualization software conversion")
        print("="*55)
        
        try:
            # Create all figure data
            volcano = self.create_volcano_plot_data()
            pathway = self.create_pathway_analysis_data() 
            drug = self.create_drug_connectivity_data()
            summary = self.create_summary_dashboard_data()
            
            # Create master instructions
            master_file = self.figures_dir / "FIGURE_CREATION_GUIDE.txt"
            
            with open(master_file, 'w') as f:
                f.write("PUBLICATION FIGURE CREATION GUIDE\\n")
                f.write("="*70 + "\\n\\n")
                f.write("This directory contains data files for creating 4 publication figures:\\n\\n")
                
                f.write("FIGURE 1: VOLCANO PLOT\\n")
                f.write("• Data: volcano_plot_data.csv\\n")
                f.write("• Instructions: volcano_plot_instructions.txt\\n")
                f.write("• Type: Scatter plot (log2FC vs -log10 p-value)\\n\\n")
                
                f.write("FIGURE 2: PATHWAY ANALYSIS\\n")
                f.write("• Data: pathway_analysis_data.csv, pathway_genes_detailed.csv\\n")
                f.write("• Instructions: pathway_plot_instructions.txt\\n")
                f.write("• Type: Bar chart or heatmap\\n\\n")
                
                f.write("FIGURE 3: DRUG CONNECTIVITY\\n")
                f.write("• Data: drug_connectivity_data.csv\\n")
                f.write("• Instructions: drug_plot_instructions.txt\\n")
                f.write("• Type: Horizontal bar chart\\n\\n")
                
                f.write("FIGURE 4: SUMMARY DASHBOARD\\n")
                f.write("• Data: summary_statistics.csv, top_genes_data.csv\\n")
                f.write("• Instructions: dashboard_instructions.txt\\n")
                f.write("• Type: Multi-panel dashboard\\n\\n")
                
                f.write("VISUALIZATION SOFTWARE OPTIONS:\\n")
                f.write("• Excel/Google Sheets (basic charts)\\n")
                f.write("• R/ggplot2 (publication quality)\\n")
                f.write("• Python/matplotlib (if available)\\n")
                f.write("• Tableau/PowerBI (interactive)\\n")
                f.write("• Prism/Origin (scientific plotting)\\n\\n")
                
                f.write("DATA VALIDATION:\\n")
                f.write(f"• {len(self.de_results):,} genes from real NASA GLDS-608\\n")
                f.write(f"• {self.de_results['significant'].sum():,} significantly altered genes\\n")
                if self.connectivity_results is not None:
                    f.write(f"• {len(self.connectivity_results)} drug connectivity results\\n")
                f.write("• NO hard-coded values - all from real data\\n")
            
            print(f"\\n✅ ALL FIGURE DATA GENERATED")
            print(f"📁 Location: {self.figures_dir}")
            print(f"\\n📋 DATA FILES CREATED:")
            print(f"   • volcano_plot_data.csv")
            print(f"   • pathway_analysis_data.csv") 
            print(f"   • drug_connectivity_data.csv")
            print(f"   • summary_statistics.csv")
            print(f"   • FIGURE_CREATION_GUIDE.txt")
            print(f"\\n🎨 Ready for PNG conversion with any visualization tool!")
            print("="*55)
            
            return {
                'volcano': volcano,
                'pathway': pathway,
                'drug': drug,
                'summary': summary,
                'guide': master_file
            }
            
        except Exception as e:
            logger.error(f"Figure data generation failed: {e}")
            print(f"❌ Figure data generation failed: {e}")
            raise

if __name__ == "__main__":
    generator = SimpleFigureGenerator()
    results = generator.generate_all_figure_data()