# Spaceflight Drug Repurposing Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![R 4.3+](https://img.shields.io/badge/R-4.3+-blue.svg)](https://www.r-project.org/)

A comprehensive computational pipeline for systematic drug repurposing to identify therapeutic countermeasures for spaceflight-induced physiological changes.

## Overview

This pipeline analyzes transcriptomic data from space biology experiments to identify drug repurposing candidates through multi-criteria evaluation including connectivity mapping, network analysis, and ADMET prediction.

### Key Features

- **Automated Data Retrieval**: Downloads and processes data from NASA GeneLab repository
- **Differential Expression Analysis**: DESeq2-based RNA-seq analysis with quality control
- **Gene Signature Generation**: Multiple signature types for drug connectivity mapping
- **Pathway Enrichment**: GSEA analysis with multiple pathway databases
- **Network Analysis**: Protein-protein interaction networks with hub gene identification
- **Connectivity Mapping**: iLINCS integration for drug-gene signature matching
- **Multi-criteria Prioritization**: Systematic scoring combining multiple evidence types
- **Novelty Assessment**: Literature-based evaluation of compound novelty
- **Comprehensive Reporting**: Automated generation of analysis reports and abstracts

## Installation

### Prerequisites

- **Python 3.8+** with pip
- **R 4.3+** with required packages
- **Git** for version control
- **Conda/Mamba** (recommended for environment management)

### Quick Start

1. **Clone the repository**:
```bash
git clone https://github.com/your-username/spaceflight-drug-repurposing.git
cd spaceflight-drug-repurposing
```

2. **Set up Python environment**:
```bash
# Using conda (recommended)
conda env create -f envs/rnaseq.yml
conda activate rnaseq-env

# Or using pip
pip install -r requirements.txt
```

3. **Set up R environment**:
```bash
# Install R packages
conda env create -f envs/rstats.yml
conda activate rstats-env

# Or install manually in R
Rscript -e "install.packages(c('BiocManager', 'devtools'))"
Rscript -e "BiocManager::install(c('DESeq2', 'fgsea', 'STRINGdb'))"
```

4. **Configure API keys** (optional):
```bash
cp .secrets.example .env
# Edit .env with your API keys
```

5. **Run the pipeline**:
```bash
# Full pipeline
snakemake --cores 8

# Or run components individually
python scripts/python/fetch_genelab.py
Rscript scripts/r/deseq2_analysis.R
```

## Pipeline Architecture

```mermaid
graph TD
    A[GeneLab Data Download] --> B[Quality Control]
    B --> C[Differential Expression]
    C --> D[Gene Signatures]
    C --> E[Pathway Enrichment]
    C --> F[Network Analysis]
    D --> G[Connectivity Mapping]
    F --> H[Hub Gene Identification]
    G --> I[Drug Target Analysis]
    H --> I
    I --> J[ADMET Prediction]
    E --> K[Multi-criteria Prioritization]
    J --> K
    K --> L[Novelty Assessment]
    L --> M[Final Report]
```

## Usage

### Basic Workflow

1. **Data Download and Preprocessing**:
```bash
# Download GLDS-608 dataset
python scripts/python/fetch_genelab.py

# Run quality control
Rscript scripts/r/qc_multiqc.R
```

2. **Differential Expression Analysis**:
```bash
# DESeq2 analysis
Rscript scripts/r/deseq2_analysis.R

# Generate gene signatures
Rscript scripts/r/build_signatures.R
```

3. **Pathway and Network Analysis**:
```bash
# GSEA pathway enrichment
Rscript scripts/r/gsea_fgsea.R

# STRING network analysis
Rscript scripts/r/string_cytoscape.R
```

4. **Drug Repurposing Analysis**:
```bash
# iLINCS connectivity mapping
python scripts/python/run_ilincs_query.py

# DrugBank target analysis
python scripts/python/drugbank_parse.py

# ADMET prediction
python scripts/python/admet_batch.py
```

5. **Prioritization and Reporting**:
```bash
# Multi-criteria prioritization
Rscript scripts/r/prioritization.R

# Novelty assessment
python scripts/python/novelty_checker.py

# Generate final report
quarto render notebooks/Report.qmd
```

### Using Snakemake (Recommended)

```bash
# Run complete pipeline
snakemake --cores 8 --use-conda

# Run specific targets
snakemake results/deseq2/de_full.csv --cores 4
snakemake results/prioritization/top_drug_candidates.csv --cores 8

# Dry run to see planned execution
snakemake -n --cores 8
```

### Configuration

Edit `workflow/config.yaml` to customize:

- **Dataset parameters**: Accession numbers, quality thresholds
- **Analysis parameters**: Statistical cutoffs, enrichment databases
- **Prioritization weights**: Relative importance of different criteria
- **API endpoints**: Database URLs and access keys

## Project Structure

```
spaceflight-drug-repurposing/
├── workflow/
│   ├── Snakefile              # Main Snakemake workflow
│   ├── config.yaml            # Configuration parameters
│   └── units.tsv              # Sample metadata
├── scripts/
│   ├── python/
│   │   ├── fetch_genelab.py   # GeneLab data downloader
│   │   ├── run_ilincs_query.py # iLINCS connectivity analysis
│   │   ├── drugbank_parse.py   # DrugBank XML parser
│   │   ├── admet_batch.py     # ADMET property prediction
│   │   ├── novelty_checker.py  # Literature novelty analysis
│   │   ├── pipeline_validation.py # QC validation
│   │   └── extract_abstract.py # Report abstract extraction
│   └── r/
│       ├── deseq2_analysis.R   # Differential expression
│       ├── qc_multiqc.R       # Quality control validation
│       ├── build_signatures.R # Gene signature generation
│       ├── gsea_fgsea.R       # Pathway enrichment
│       ├── string_cytoscape.R # Network analysis
│       └── prioritization.R   # Multi-criteria ranking
├── tests/
│   ├── test_downloads.py      # Data download tests
│   ├── test_deseq2.R         # DESeq2 analysis tests
│   ├── test_ilincs.py        # Connectivity mapping tests
│   └── test_prioritization.R  # Prioritization tests
├── notebooks/
│   └── Report.qmd            # Comprehensive analysis report
├── envs/
│   ├── rnaseq.yml           # Python environment
│   └── rstats.yml           # R environment
├── data/                    # Input data (created during execution)
├── results/                 # Analysis outputs
├── logs/                    # Execution logs
└── docs/                    # Documentation
```

## Data Sources

### Primary Dataset
- **GLDS-608**: Human aortic vascular smooth muscle cells (SpaceX CRS-17)
- **Organism**: Homo sapiens
- **Platform**: Illumina NovaSeq 6000
- **Conditions**: Microgravity vs. Ground control

### Reference Databases
- **GeneLab**: NASA's omics database for spaceflight experiments
- **STRING**: Protein-protein interaction networks
- **MSigDB**: Molecular signatures database for pathway analysis
- **iLINCS**: Connectivity mapping platform
- **DrugBank**: Comprehensive drug and target database
- **PubMed**: Literature search for novelty assessment

## Key Outputs

### Analysis Results
- `results/deseq2/`: Differential expression results and QC plots
- `results/signatures/`: Gene signatures for drug connectivity
- `results/gsea/`: Pathway enrichment analysis
- `results/network/`: Protein interaction networks and hub genes
- `results/prioritization/`: Ranked drug candidates with scores

### Reports
- `notebooks/Report.html`: Comprehensive analysis report
- `results/abstracts/`: Conference-ready abstracts
- `results/validation/`: Pipeline validation dashboard

### Drug Candidates
Top-ranked compounds with:
- Connectivity scores (reverse correlation with disease signature)
- Target evidence (known mechanisms and pathways)
- Network centrality (importance in interaction networks)
- ADMET properties (safety and pharmacokinetics)
- Novelty scores (literature-based assessment)

## API Keys and Configuration

Create a `.env` file with API keys (optional but recommended):

```bash
# iLINCS connectivity mapping
ILINCS_API_KEY=your_ilincs_key

# ADMET property prediction
ADMET_API_KEY=your_admet_key

# STRING protein interactions
STRING_API_KEY=your_string_key

# NCBI/PubMed literature search
NCBI_API_KEY=your_ncbi_key
```

**Note**: The pipeline includes fallback mechanisms and can generate mock data for testing when API keys are not available.

## Testing

Run the test suite to validate installation and functionality:

```bash
# Python tests
python -m pytest tests/test_downloads.py -v
python -m pytest tests/test_ilincs.py -v

# R tests
Rscript tests/test_deseq2.R
Rscript tests/test_prioritization.R

# Pipeline validation
python scripts/python/pipeline_validation.py
```

## Performance and Scalability

### System Requirements
- **Minimum**: 8 GB RAM, 4 CPU cores, 50 GB storage
- **Recommended**: 32 GB RAM, 16 CPU cores, 200 GB storage
- **Runtime**: 2-6 hours for complete pipeline (depends on hardware)

### Optimization Tips
- Use SSD storage for faster I/O
- Increase parallel processing with `--cores` parameter
- Use conda environments for reproducible package management
- Monitor memory usage for large datasets

## Contributing

We welcome contributions! Please see our [Contributing Guidelines](CONTRIBUTING.md).

### Development Setup
```bash
# Install development dependencies
pip install -e .[dev]

# Run pre-commit hooks
pre-commit install

# Run full test suite
make test
```

### Code Style
- Python: PEP 8 with black formatter
- R: tidyverse style guide
- Documentation: Google-style docstrings

## Citation

If you use this pipeline in your research, please cite:

```bibtex
@software{spaceflight_drug_repurposing,
  title = {Spaceflight Drug Repurposing Pipeline},
  author = {Your Name},
  year = {2024},
  url = {https://github.com/your-username/spaceflight-drug-repurposing},
  version = {1.0.0}
}
```

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

- **NASA GeneLab** for providing open access to spaceflight omics data
- **iLINCS** team for connectivity mapping platform
- **STRING** database for protein interaction data
- **Bioconductor** community for R/Bioconductor packages
- **Snakemake** developers for workflow management

## Support

### Documentation
- [Wiki](https://github.com/your-username/spaceflight-drug-repurposing/wiki): Detailed tutorials and examples
- [API Reference](https://your-username.github.io/spaceflight-drug-repurposing/): Function documentation

### Getting Help
- **Issues**: [GitHub Issues](https://github.com/your-username/spaceflight-drug-repurposing/issues)
- **Discussions**: [GitHub Discussions](https://github.com/your-username/spaceflight-drug-repurposing/discussions)
- **Email**: your.email@institution.edu

### Troubleshooting

#### Common Issues

1. **Memory errors during DESeq2**:
   ```bash
   # Reduce memory usage
   export R_MAX_VSIZE=32G
   ```

2. **API rate limiting**:
   ```bash
   # Increase delays in configuration
   # Set API keys for higher rate limits
   ```

3. **Package installation failures**:
   ```bash
   # Use conda for better dependency resolution
   conda install bioconda::bioconductor-deseq2
   ```

4. **Snakemake execution errors**:
   ```bash
   # Check log files
   snakemake --cores 1 --verbose
   
   # Force re-run specific rules
   snakemake --forcerun results/deseq2/de_full.csv
   ```

## Roadmap

### Version 1.1 (Planned)
- [ ] Integration with additional connectivity mapping databases
- [ ] Machine learning models for ADMET prediction
- [ ] Support for multi-species analysis
- [ ] Real-time pipeline monitoring dashboard

### Version 1.2 (Future)
- [ ] Cloud deployment (AWS, GCP)
- [ ] Integration with clinical trial databases
- [ ] Advanced network pharmacology methods
- [ ] Automated regulatory document generation

## Related Projects

- [NASA GeneLab](https://genelab.nasa.gov/): Space biology omics database
- [iLINCS](https://www.ilincs.org/): Connectivity mapping platform
- [LINCS L1000](https://lincsproject.org/): Large-scale connectivity mapping
- [Drug Repurposing Hub](https://www.broadinstitute.org/drug-repurposing-hub): Comprehensive drug database

---

**Disclaimer**: This pipeline is for research purposes only. Drug repurposing candidates identified through computational methods require extensive experimental validation and regulatory approval before clinical use.