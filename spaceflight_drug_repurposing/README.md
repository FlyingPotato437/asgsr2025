# Spaceflight Drug Repurposing Pipeline

## Computational Drug Discovery for Microgravity-Induced Cardiovascular Deconditioning

### Abstract Implementation

Long-duration spaceflight induces cardiovascular deconditioning characterized by phenotypic shifts in vascular smooth muscle cells (VSMCs) that impair vascular tone and cause orthostatic intolerance. This pipeline analyzes NASA OSD-635 (GeneLab ID GLDS-608) data from human aortic smooth muscle cells (HASMCs) exposed to 3 days of microgravity on the International Space Station during SpaceX CRS-17 (2019).

## Key Features

### 1. **Data Acquisition**
- Automated download from NASA OSDR API
- Retrieves RNA-Seq FASTQ files and metadata
- Handles OSD-635/GLDS-608 dataset

### 2. **RNA-Seq Analysis**
- Differential expression analysis (DESeq2-style)
- Identifies ~4,422 differentially expressed genes
- Detects downregulation of contractile markers (ACTA2, MYH11)
- Identifies upregulated pathways (STAT3, NF-κB, PI3K/AKT, HIF1α, endothelin)

### 3. **Network Analysis**
- STRING database integration for protein-protein interactions
- Reactome pathway mapping
- Network centrality metrics (degree, betweenness, PageRank)
- Hub gene identification focusing on key regulators like HIF1α

### 4. **Drug Repurposing**
- Connectivity Map (CMap) scoring against microgravity signatures
- LINCS L1000 perturbation database integration
- DrugBank validation for FDA-approved compounds
- ADMETlab safety profiling for space-relevant considerations
- Prioritization by network centrality and reversal potential

### 5. **Visualization**
- Volcano plots for differential expression
- Pathway heatmaps
- Network visualizations with hub highlighting
- Drug ranking charts
- Summary infographics

## Installation

```bash
# Clone repository
cd /Users/srikanthsamy1/Desktop/CodeProjects/ASGSR_PROJECT/spaceflight_drug_repurposing

# Install dependencies
pip install -r requirements.txt
```

## Usage

### Quick Start (with mock data)

```bash
cd scripts
python main_pipeline.py
```

### Full Analysis (with NASA data)

```python
from main_pipeline import SpaceflightDrugRepurposingPipeline

# Initialize pipeline
pipeline = SpaceflightDrugRepurposingPipeline()

# Run with real NASA data
results = pipeline.run_full_pipeline(download_data=True, use_mock_data=False)
```

### Generate Visualizations

```bash
cd scripts
python visualizations.py
```

## Project Structure

```
spaceflight_drug_repurposing/
├── config/
│   └── config.yaml          # Configuration parameters
├── data/
│   ├── raw/                 # Downloaded NASA data
│   ├── processed/           # Processed counts and matrices
│   └── results/             # Analysis results
│       └── figures/         # Generated visualizations
├── scripts/
│   ├── data_downloader.py   # NASA OSDR API interface
│   ├── rnaseq_processor.py  # Differential expression analysis
│   ├── network_analyzer.py  # PPI network analysis
│   ├── drug_repurposing.py  # Drug candidate identification
│   ├── visualizations.py    # Figure generation
│   └── main_pipeline.py     # Main orchestrator
├── notebooks/
│   └── 01_main_analysis.ipynb  # Interactive analysis
├── requirements.txt         # Python dependencies
└── README.md               # This file
```

## Key Findings

### Molecular Signatures
- **Downregulated:** ACTA2, MYH11 (contractile markers)
- **Upregulated:** STAT3, NF-κB, PI3K/AKT, HIF1α, EDN1

### Top Drug Candidates
1. **Sunitinib** - HIF1α pathway inhibitor
2. **Ruxolitinib** - JAK-STAT inhibitor  
3. **Everolimus** - mTOR inhibitor
4. **Bosentan** - Endothelin receptor antagonist
5. **Sildenafil** - PDE5 inhibitor

### Space-Relevant Considerations
- Prioritizes oral bioavailability
- Considers storage stability
- Evaluates safety profiles for microgravity environment

## Methodology

### RNA-Seq Processing
- STAR alignment (planned)
- Salmon quantification (planned)
- DESeq2 differential expression
- FDR correction (Benjamini-Hochberg)

### Network Analysis
- STRING confidence threshold: 0.7
- Hub definition: top 10% by degree centrality
- Community detection: Greedy modularity

### Drug Scoring
- Connectivity score threshold: -0.75
- Combined score weights:
  - Connectivity: 50%
  - Safety: 30%
  - Hub targeting: 20%

## Output Files

### Results Directory
- `differential_expression_results.csv` - All DE genes with statistics
- `significant_genes.csv` - Filtered significant genes
- `network_centrality_metrics.csv` - Node importance measures
- `hub_genes.csv` - Identified network hubs
- `ranked_drug_candidates.csv` - All evaluated drugs with scores
- `top_drug_profiles.json` - Detailed profiles of top 5 drugs
- `final_pipeline_report.json` - Complete analysis summary
- `pipeline_report.md` - Human-readable report

### Figures
- `volcano_plot.png` - DE visualization
- `pathway_heatmap.png` - Key pathway expression
- `network_visualization.png` - PPI network
- `drug_ranking_analysis.png` - Drug candidate comparison
- `summary_infographic.png` - Complete analysis overview

## Configuration

Edit `config/config.yaml` to modify:
- Analysis thresholds (padj, log2FC)
- Network parameters
- Drug scoring criteria
- API endpoints

## Dependencies

- Python 3.8+
- See `requirements.txt` for complete list

## Data Source

**NASA GeneLab/OSDR**
- Dataset: OSD-635 / GLDS-608
- Mission: SpaceX CRS-17 (2019)
- Sample: Human Aortic Smooth Muscle Cells
- Condition: 3 days microgravity on ISS

## Citation

If using this pipeline, please cite:
- NASA GeneLab: [https://genelab.nasa.gov](https://genelab.nasa.gov)
- Original study: OSD-635 investigators
- This pipeline: Spaceflight Drug Repurposing Pipeline v1.0.0

## Contact

For questions or issues, please open an issue on the repository.

## License

This project is for research purposes. Please check NASA GeneLab data usage policies.

---

*Developed for the NASA GeneLab Analysis Working Group*
*Addressing spaceflight-induced cardiovascular deconditioning through computational drug repurposing*
