#!/usr/bin/env python3
"""
Novelty Checker for Drug Repurposing Candidates
Literature search and novelty analysis for spaceflight countermeasures
"""

import os
import sys
import json
import logging
import requests
import time
import pandas as pd
from pathlib import Path
from typing import Dict, List, Optional, Tuple
from urllib.parse import quote_plus
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from datetime import datetime, timedelta
import yaml
import re
from collections import defaultdict, Counter
import nltk
from nltk.corpus import stopwords
from nltk.tokenize import word_tokenize
import matplotlib.pyplot as plt
import seaborn as sns
from wordcloud import WordCloud


@dataclass
class LiteratureResult:
    """Container for literature search results"""
    pmid: str
    title: str
    abstract: str
    authors: List[str]
    journal: str
    publication_date: str
    keywords: List[str]
    mesh_terms: List[str]
    relevance_score: float


class NoveltyChecker:
    """Literature search and novelty analysis for drug repurposing"""
    
    def __init__(self, config_path: str = "workflow/config.yaml"):
        """Initialize novelty checker with configuration"""
        self.setup_logging()
        self.load_config(config_path)
        self.session = requests.Session()
        self.session.headers.update({
            'User-Agent': 'NoveltyChecker/1.0 (spaceflight-drug-repurposing)',
            'Tool': 'spaceflight_drug_repurposing',
            'Email': 'researcher@example.com'
        })
        
        # Download NLTK data if needed
        self.setup_nltk()
        
        # API rate limiting
        self.last_request_time = 0
        self.min_request_interval = 0.34  # NCBI rate limit: 3 requests/second with API key
        
    def setup_logging(self):
        """Setup logging configuration"""
        # Create logs directory
        Path("logs/novelty").mkdir(parents=True, exist_ok=True)
        
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler('logs/novelty/novelty_analysis.log'),
                logging.StreamHandler()
            ]
        )
        self.logger = logging.getLogger(__name__)
        
    def setup_nltk(self):
        """Setup NLTK data"""
        try:
            import nltk
            nltk.data.find('tokenizers/punkt')
            nltk.data.find('corpora/stopwords')
        except LookupError:
            self.logger.info("Downloading NLTK data")
            nltk.download('punkt', quiet=True)
            nltk.download('stopwords', quiet=True)
            
    def load_config(self, config_path: str):
        """Load configuration from yaml file"""
        try:
            with open(config_path, 'r') as f:
                self.config = yaml.safe_load(f)
        except FileNotFoundError:
            self.logger.warning(f"Config file {config_path} not found, using defaults")
            self.config = {
                'literature': {
                    'pubmed_api': 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils',
                    'crossref_api': 'https://api.crossref.org',
                    'scholar_terms': ['spaceflight', 'microgravity', 'drug repurposing'],
                    'max_results': 100
                },
                'api_keys': {
                    'pubmed_key': os.getenv('NCBI_API_KEY', '')
                }
            }
    
    def rate_limit(self):
        """Implement rate limiting for API requests"""
        current_time = time.time()
        time_since_last = current_time - self.last_request_time
        
        if time_since_last < self.min_request_interval:
            sleep_time = self.min_request_interval - time_since_last
            time.sleep(sleep_time)
        
        self.last_request_time = time.time()
    
    def search_pubmed(self, query: str, max_results: int = 100) -> List[str]:
        """
        Search PubMed for articles
        
        Args:
            query: Search query
            max_results: Maximum number of results to return
            
        Returns:
            List of PubMed IDs
        """
        self.logger.info(f"Searching PubMed for: {query}")
        
        # ESearch to get PMIDs
        esearch_url = f"{self.config['literature']['pubmed_api']}/esearch.fcgi"
        params = {
            'db': 'pubmed',
            'term': query,
            'retmode': 'json',
            'retmax': max_results,
            'sort': 'relevance',
            'tool': 'spaceflight_drug_repurposing',
            'email': 'researcher@example.com'
        }
        
        # Add API key if available
        api_key = self.config.get('api_keys', {}).get('pubmed_key', '')
        if api_key:
            params['api_key'] = api_key
        
        try:
            self.rate_limit()
            response = self.session.get(esearch_url, params=params, timeout=30)
            response.raise_for_status()
            
            data = response.json()
            pmids = data.get('esearchresult', {}).get('idlist', [])
            
            self.logger.info(f"Found {len(pmids)} articles")
            return pmids
            
        except Exception as e:
            self.logger.error(f"PubMed search failed: {str(e)}")
            return []
    
    def fetch_article_details(self, pmids: List[str]) -> List[LiteratureResult]:
        """
        Fetch detailed information for articles
        
        Args:
            pmids: List of PubMed IDs
            
        Returns:
            List of LiteratureResult objects
        """
        if not pmids:
            return []
        
        self.logger.info(f"Fetching details for {len(pmids)} articles")
        
        # Batch PMIDs to avoid URL length limits
        batch_size = 200
        all_results = []
        
        for i in range(0, len(pmids), batch_size):
            batch_pmids = pmids[i:i + batch_size]
            batch_results = self._fetch_batch_details(batch_pmids)
            all_results.extend(batch_results)
        
        return all_results
    
    def _fetch_batch_details(self, pmids: List[str]) -> List[LiteratureResult]:
        """Fetch details for a batch of PMIDs"""
        efetch_url = f"{self.config['literature']['pubmed_api']}/efetch.fcgi"
        params = {
            'db': 'pubmed',
            'id': ','.join(pmids),
            'retmode': 'xml',
            'tool': 'spaceflight_drug_repurposing',
            'email': 'researcher@example.com'
        }
        
        # Add API key if available
        api_key = self.config.get('api_keys', {}).get('pubmed_key', '')
        if api_key:
            params['api_key'] = api_key
        
        try:
            self.rate_limit()
            response = self.session.get(efetch_url, params=params, timeout=60)
            response.raise_for_status()
            
            return self._parse_pubmed_xml(response.text)
            
        except Exception as e:
            self.logger.error(f"Failed to fetch article details: {str(e)}")
            return []
    
    def _parse_pubmed_xml(self, xml_content: str) -> List[LiteratureResult]:
        """Parse PubMed XML response"""
        results = []
        
        try:
            root = ET.fromstring(xml_content)
            
            for article in root.findall('.//PubmedArticle'):
                try:
                    # Extract PMID
                    pmid_elem = article.find('.//PMID')
                    pmid = pmid_elem.text if pmid_elem is not None else ''
                    
                    # Extract title
                    title_elem = article.find('.//ArticleTitle')
                    title = self._clean_text(title_elem.text) if title_elem is not None else ''
                    
                    # Extract abstract
                    abstract_texts = []
                    for abstract_text in article.findall('.//AbstractText'):
                        if abstract_text.text:
                            abstract_texts.append(self._clean_text(abstract_text.text))
                    abstract = ' '.join(abstract_texts)
                    
                    # Extract authors
                    authors = []
                    for author in article.findall('.//Author'):
                        last_name = author.find('LastName')
                        first_name = author.find('ForeName')
                        if last_name is not None and first_name is not None:
                            authors.append(f"{last_name.text}, {first_name.text}")
                    
                    # Extract journal
                    journal_elem = article.find('.//Journal/Title')
                    journal = journal_elem.text if journal_elem is not None else ''
                    
                    # Extract publication date
                    pub_date = self._extract_publication_date(article)
                    
                    # Extract keywords
                    keywords = []
                    for keyword in article.findall('.//Keyword'):
                        if keyword.text:
                            keywords.append(keyword.text)
                    
                    # Extract MeSH terms
                    mesh_terms = []
                    for mesh in article.findall('.//MeshHeading/DescriptorName'):
                        if mesh.text:
                            mesh_terms.append(mesh.text)
                    
                    # Calculate relevance score (placeholder)
                    relevance_score = 0.5
                    
                    result = LiteratureResult(
                        pmid=pmid,
                        title=title,
                        abstract=abstract,
                        authors=authors,
                        journal=journal,
                        publication_date=pub_date,
                        keywords=keywords,
                        mesh_terms=mesh_terms,
                        relevance_score=relevance_score
                    )
                    
                    results.append(result)
                    
                except Exception as e:
                    self.logger.warning(f"Failed to parse article: {str(e)}")
                    continue
        
        except ET.ParseError as e:
            self.logger.error(f"Failed to parse XML: {str(e)}")
        
        return results
    
    def _clean_text(self, text: str) -> str:
        """Clean text by removing HTML tags and normalizing whitespace"""
        if not text:
            return ''
        
        # Remove HTML tags
        text = re.sub(r'<[^>]+>', '', text)
        
        # Normalize whitespace
        text = re.sub(r'\s+', ' ', text).strip()
        
        return text
    
    def _extract_publication_date(self, article) -> str:
        """Extract publication date from article XML"""
        try:
            # Try PubDate first
            pub_date = article.find('.//PubDate')
            if pub_date is not None:
                year = pub_date.find('Year')
                month = pub_date.find('Month')
                day = pub_date.find('Day')
                
                if year is not None:
                    date_str = year.text
                    if month is not None:
                        date_str += f"-{month.text}"
                        if day is not None:
                            date_str += f"-{day.text}"
                    return date_str
            
            # Try MedlineDate as fallback
            medline_date = article.find('.//MedlineDate')
            if medline_date is not None and medline_date.text:
                return medline_date.text[:10]  # Take first 10 characters
            
        except Exception:
            pass
        
        return ''
    
    def calculate_novelty_scores(self, compounds: List[str], 
                                literature_results: List[LiteratureResult]) -> Dict[str, Dict]:
        """
        Calculate novelty scores for compounds
        
        Args:
            compounds: List of compound names
            literature_results: List of literature search results
            
        Returns:
            Dictionary with novelty scores for each compound
        """
        self.logger.info("Calculating novelty scores")
        
        novelty_scores = {}
        spaceflight_terms = [
            'spaceflight', 'microgravity', 'weightlessness', 'space flight',
            'zero gravity', 'simulated microgravity', 'space medicine',
            'astronaut', 'cosmonauts', 'space environment', 'orbital flight',
            'ISS', 'international space station', 'space mission'
        ]
        
        for compound in compounds:
            scores = self._calculate_compound_novelty(compound, literature_results, spaceflight_terms)
            novelty_scores[compound] = scores
        
        return novelty_scores
    
    def _calculate_compound_novelty(self, compound: str, literature_results: List[LiteratureResult],
                                   spaceflight_terms: List[str]) -> Dict:
        """Calculate novelty score for a single compound"""
        compound_lower = compound.lower()
        
        # Count mentions in different contexts
        total_mentions = 0
        spaceflight_mentions = 0
        recent_mentions = 0  # Last 5 years
        high_impact_mentions = 0
        
        current_year = datetime.now().year
        cutoff_year = current_year - 5
        
        # High-impact journals (simplified list)
        high_impact_journals = {
            'nature', 'science', 'cell', 'nejm', 'lancet', 'pnas',
            'nature medicine', 'nature biotechnology', 'cell metabolism',
            'npj microgravity', 'aerospace medicine', 'aviation space'
        }
        
        relevant_articles = []
        
        for result in literature_results:
            # Check if compound is mentioned
            title_lower = result.title.lower()
            abstract_lower = result.abstract.lower()
            
            compound_in_title = compound_lower in title_lower
            compound_in_abstract = compound_lower in abstract_lower
            
            if compound_in_title or compound_in_abstract:
                total_mentions += 1
                relevant_articles.append(result)
                
                # Check for spaceflight context
                text_combined = (title_lower + ' ' + abstract_lower).lower()
                if any(term in text_combined for term in spaceflight_terms):
                    spaceflight_mentions += 1
                
                # Check publication year
                try:
                    pub_year = int(result.publication_date[:4]) if result.publication_date else 0
                    if pub_year >= cutoff_year:
                        recent_mentions += 1
                except (ValueError, IndexError):
                    pass
                
                # Check journal impact
                journal_lower = result.journal.lower()
                if any(journal in journal_lower for journal in high_impact_journals):
                    high_impact_mentions += 1
        
        # Calculate novelty metrics
        novelty_metrics = {
            'total_mentions': total_mentions,
            'spaceflight_mentions': spaceflight_mentions,
            'recent_mentions': recent_mentions,
            'high_impact_mentions': high_impact_mentions,
            'relevant_articles': len(relevant_articles),
            'spaceflight_ratio': spaceflight_mentions / max(total_mentions, 1),
            'recent_ratio': recent_mentions / max(total_mentions, 1),
            'impact_ratio': high_impact_mentions / max(total_mentions, 1)
        }
        
        # Calculate composite novelty score (0-1, higher = more novel)
        # Novel compounds have fewer mentions, especially in spaceflight context
        if total_mentions == 0:
            novelty_score = 1.0  # Completely novel
        else:
            # Base score inversely related to total mentions
            base_score = 1.0 / (1.0 + total_mentions * 0.1)
            
            # Penalty for spaceflight mentions (less novel if already studied)
            spaceflight_penalty = spaceflight_mentions * 0.2
            
            # Bonus for being understudied in recent years
            recency_bonus = (1.0 - novelty_metrics['recent_ratio']) * 0.1
            
            novelty_score = max(0, min(1.0, base_score - spaceflight_penalty + recency_bonus))
        
        novelty_metrics['novelty_score'] = novelty_score
        novelty_metrics['novelty_category'] = self._categorize_novelty(novelty_score)
        
        return novelty_metrics
    
    def _categorize_novelty(self, score: float) -> str:
        """Categorize novelty score"""
        if score >= 0.8:
            return "High novelty"
        elif score >= 0.6:
            return "Moderate novelty"
        elif score >= 0.4:
            return "Low novelty"
        else:
            return "Well-studied"
    
    def search_compound_literature(self, compound: str) -> List[LiteratureResult]:
        """Search literature for a specific compound"""
        # Create comprehensive search query
        queries = [
            f'"{compound}" AND (spaceflight OR microgravity OR "space medicine")',
            f'"{compound}" AND (countermeasure OR "bone loss" OR "muscle atrophy")',
            f'"{compound}" AND (astronaut OR "space environment")',
            f'"{compound}"[Title] AND (therapy OR treatment OR drug)'
        ]
        
        all_pmids = set()
        
        for query in queries:
            pmids = self.search_pubmed(query, max_results=50)
            all_pmids.update(pmids)
        
        # Fetch details for all unique PMIDs
        pmids_list = list(all_pmids)[:100]  # Limit to prevent overwhelming
        return self.fetch_article_details(pmids_list)
    
    def analyze_literature_trends(self, literature_results: List[LiteratureResult]) -> Dict:
        """Analyze trends in literature"""
        self.logger.info("Analyzing literature trends")
        
        # Publication timeline
        years = []
        for result in literature_results:
            try:
                year = int(result.publication_date[:4]) if result.publication_date else 0
                if 1990 <= year <= datetime.now().year:
                    years.append(year)
            except (ValueError, IndexError):
                pass
        
        year_counts = Counter(years)
        
        # Journal analysis
        journals = [result.journal for result in literature_results if result.journal]
        journal_counts = Counter(journals)
        
        # Keyword analysis
        all_keywords = []
        for result in literature_results:
            all_keywords.extend(result.keywords)
            all_keywords.extend(result.mesh_terms)
        
        keyword_counts = Counter(all_keywords)
        
        # Author analysis
        all_authors = []
        for result in literature_results:
            all_authors.extend(result.authors)
        
        author_counts = Counter(all_authors)
        
        trends = {
            'total_articles': len(literature_results),
            'year_range': [min(years), max(years)] if years else [0, 0],
            'publication_timeline': dict(year_counts.most_common()),
            'top_journals': dict(journal_counts.most_common(10)),
            'top_keywords': dict(keyword_counts.most_common(20)),
            'top_authors': dict(author_counts.most_common(10)),
            'recent_growth': self._calculate_recent_growth(year_counts)
        }
        
        return trends
    
    def _calculate_recent_growth(self, year_counts: Counter) -> Dict:
        """Calculate recent publication growth"""
        current_year = datetime.now().year
        last_5_years = sum(year_counts[year] for year in range(current_year - 4, current_year + 1))
        previous_5_years = sum(year_counts[year] for year in range(current_year - 9, current_year - 4))
        
        growth_rate = 0
        if previous_5_years > 0:
            growth_rate = (last_5_years - previous_5_years) / previous_5_years
        
        return {
            'last_5_years': last_5_years,
            'previous_5_years': previous_5_years,
            'growth_rate': growth_rate
        }
    
    def create_visualizations(self, novelty_scores: Dict, literature_trends: Dict):
        """Create visualizations for novelty analysis"""
        self.logger.info("Creating novelty analysis visualizations")
        
        # Create output directory
        Path("results/novelty").mkdir(parents=True, exist_ok=True)
        
        # 1. Novelty score distribution
        self._plot_novelty_distribution(novelty_scores)
        
        # 2. Publication timeline
        self._plot_publication_timeline(literature_trends)
        
        # 3. Novelty vs mentions scatter plot
        self._plot_novelty_vs_mentions(novelty_scores)
        
        # 4. Journal distribution
        self._plot_journal_distribution(literature_trends)
        
        # 5. Keyword word cloud
        self._create_keyword_wordcloud(literature_trends)
    
    def _plot_novelty_distribution(self, novelty_scores: Dict):
        """Plot distribution of novelty scores"""
        scores = [data['novelty_score'] for data in novelty_scores.values()]
        categories = [data['novelty_category'] for data in novelty_scores.values()]
        
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
        
        # Histogram of scores
        ax1.hist(scores, bins=20, alpha=0.7, color='skyblue', edgecolor='black')
        ax1.set_xlabel('Novelty Score')
        ax1.set_ylabel('Number of Compounds')
        ax1.set_title('Distribution of Novelty Scores')
        ax1.grid(True, alpha=0.3)
        
        # Category counts
        category_counts = Counter(categories)
        categories_ordered = ['High novelty', 'Moderate novelty', 'Low novelty', 'Well-studied']
        counts = [category_counts.get(cat, 0) for cat in categories_ordered]
        
        colors = ['green', 'orange', 'red', 'gray']
        ax2.bar(categories_ordered, counts, color=colors, alpha=0.7)
        ax2.set_xlabel('Novelty Category')
        ax2.set_ylabel('Number of Compounds')
        ax2.set_title('Compounds by Novelty Category')
        ax2.tick_params(axis='x', rotation=45)
        
        plt.tight_layout()
        plt.savefig('results/novelty/novelty_distribution.png', dpi=300, bbox_inches='tight')
        plt.close()
    
    def _plot_publication_timeline(self, literature_trends: Dict):
        """Plot publication timeline"""
        timeline = literature_trends['publication_timeline']
        
        if not timeline:
            return
        
        years = sorted(timeline.keys())
        counts = [timeline[year] for year in years]
        
        plt.figure(figsize=(12, 6))
        plt.plot(years, counts, marker='o', linewidth=2, markersize=6)
        plt.xlabel('Year')
        plt.ylabel('Number of Publications')
        plt.title('Publication Timeline: Spaceflight Drug Research')
        plt.grid(True, alpha=0.3)
        
        # Add trend line
        if len(years) > 1:
            z = np.polyfit(years, counts, 1)
            p = np.poly1d(z)
            plt.plot(years, p(years), "--", alpha=0.7, color='red', 
                    label=f'Trend (slope: {z[0]:.2f})')
            plt.legend()
        
        plt.savefig('results/novelty/publication_timeline.png', dpi=300, bbox_inches='tight')
        plt.close()
    
    def _plot_novelty_vs_mentions(self, novelty_scores: Dict):
        """Plot novelty score vs total mentions"""
        compounds = list(novelty_scores.keys())
        x_values = [novelty_scores[comp]['total_mentions'] for comp in compounds]
        y_values = [novelty_scores[comp]['novelty_score'] for comp in compounds]
        colors = [novelty_scores[comp]['spaceflight_mentions'] for comp in compounds]
        
        plt.figure(figsize=(10, 8))
        scatter = plt.scatter(x_values, y_values, c=colors, cmap='viridis', 
                             alpha=0.7, s=60, edgecolors='black', linewidth=0.5)
        
        plt.xlabel('Total Literature Mentions')
        plt.ylabel('Novelty Score')
        plt.title('Novelty Score vs Literature Mentions')
        plt.colorbar(scatter, label='Spaceflight-specific Mentions')
        
        # Add annotations for highly novel compounds
        for i, comp in enumerate(compounds):
            if y_values[i] > 0.8:  # High novelty
                plt.annotate(comp, (x_values[i], y_values[i]), 
                           xytext=(5, 5), textcoords='offset points',
                           fontsize=8, alpha=0.8)
        
        plt.grid(True, alpha=0.3)
        plt.savefig('results/novelty/novelty_vs_mentions.png', dpi=300, bbox_inches='tight')
        plt.close()
    
    def _plot_journal_distribution(self, literature_trends: Dict):
        """Plot top journals"""
        top_journals = literature_trends['top_journals']
        
        if not top_journals:
            return
        
        # Take top 10 journals
        journals = list(top_journals.keys())[:10]
        counts = list(top_journals.values())[:10]
        
        plt.figure(figsize=(12, 8))
        bars = plt.barh(journals, counts, alpha=0.7, color='steelblue')
        plt.xlabel('Number of Publications')
        plt.ylabel('Journal')
        plt.title('Top Journals in Spaceflight Drug Research')
        
        # Add value labels on bars
        for bar, count in zip(bars, counts):
            plt.text(bar.get_width() + 0.1, bar.get_y() + bar.get_height()/2, 
                    str(count), ha='left', va='center')
        
        plt.tight_layout()
        plt.savefig('results/novelty/journal_distribution.png', dpi=300, bbox_inches='tight')
        plt.close()
    
    def _create_keyword_wordcloud(self, literature_trends: Dict):
        """Create word cloud from keywords"""
        keywords = literature_trends['top_keywords']
        
        if not keywords:
            return
        
        try:
            wordcloud = WordCloud(width=800, height=400, 
                                background_color='white',
                                max_words=100,
                                colormap='viridis').generate_from_frequencies(keywords)
            
            plt.figure(figsize=(12, 6))
            plt.imshow(wordcloud, interpolation='bilinear')
            plt.axis('off')
            plt.title('Most Common Keywords in Spaceflight Drug Literature')
            plt.savefig('results/novelty/keyword_wordcloud.png', dpi=300, bbox_inches='tight')
            plt.close()
            
        except Exception as e:
            self.logger.warning(f"Failed to create word cloud: {str(e)}")
    
    def export_results(self, novelty_scores: Dict, literature_trends: Dict):
        """Export novelty analysis results"""
        self.logger.info("Exporting novelty analysis results")
        
        # Create output directory
        Path("results/novelty").mkdir(parents=True, exist_ok=True)
        
        # 1. Export novelty scores
        novelty_df = pd.DataFrame.from_dict(novelty_scores, orient='index')
        novelty_df.index.name = 'compound_name'
        novelty_df = novelty_df.reset_index()
        novelty_df = novelty_df.sort_values('novelty_score', ascending=False)
        
        novelty_df.to_csv('results/novelty/compound_novelty_scores.csv', index=False)
        
        # 2. Export high novelty compounds
        high_novelty = novelty_df[novelty_df['novelty_score'] >= 0.8]
        high_novelty.to_csv('results/novelty/high_novelty_compounds.csv', index=False)
        
        # 3. Export literature trends
        with open('results/novelty/literature_trends.json', 'w') as f:
            json.dump(literature_trends, f, indent=2, default=str)
        
        # 4. Create summary report
        self._create_summary_report(novelty_scores, literature_trends)
        
        self.logger.info("Novelty analysis results exported to results/novelty/")
    
    def _create_summary_report(self, novelty_scores: Dict, literature_trends: Dict):
        """Create summary report"""
        high_novelty_compounds = [
            comp for comp, data in novelty_scores.items() 
            if data['novelty_score'] >= 0.8
        ]
        
        moderate_novelty_compounds = [
            comp for comp, data in novelty_scores.items() 
            if 0.6 <= data['novelty_score'] < 0.8
        ]
        
        summary = {
            'timestamp': datetime.now().isoformat(),
            'total_compounds_analyzed': len(novelty_scores),
            'high_novelty_compounds': len(high_novelty_compounds),
            'moderate_novelty_compounds': len(moderate_novelty_compounds),
            'literature_articles_analyzed': literature_trends['total_articles'],
            'top_novel_compounds': high_novelty_compounds[:10],
            'research_growth_rate': literature_trends.get('recent_growth', {}).get('growth_rate', 0),
            'recommendations': []
        }
        
        # Generate recommendations
        if len(high_novelty_compounds) > 0:
            summary['recommendations'].append(
                f"Consider prioritizing {len(high_novelty_compounds)} high-novelty compounds for experimental validation"
            )
        
        if literature_trends.get('recent_growth', {}).get('growth_rate', 0) > 0:
            summary['recommendations'].append(
                "Increasing research interest in spaceflight countermeasures - monitor recent publications"
            )
        
        if len(moderate_novelty_compounds) > len(high_novelty_compounds):
            summary['recommendations'].append(
                "Many compounds have moderate novelty - review existing literature for potential gaps"
            )
        
        with open('results/novelty/novelty_summary.json', 'w') as f:
            json.dump(summary, f, indent=2)
    
    def run_comprehensive_analysis(self, compounds: List[str]) -> Tuple[Dict, Dict]:
        """
        Run comprehensive novelty analysis
        
        Args:
            compounds: List of compound names to analyze
            
        Returns:
            Tuple of (novelty_scores, literature_trends)
        """
        self.logger.info(f"Starting comprehensive novelty analysis for {len(compounds)} compounds")
        
        # Search literature for spaceflight and drug repurposing
        general_queries = [
            'spaceflight AND (drug OR therapeutic OR countermeasure)',
            'microgravity AND (therapy OR treatment OR pharmacology)',
            '"space medicine" AND (drug repurposing OR drug repositioning)',
            'astronaut AND (medication OR pharmaceutical)'
        ]
        
        all_pmids = set()
        for query in general_queries:
            pmids = self.search_pubmed(query, max_results=200)
            all_pmids.update(pmids)
        
        # Search for specific compounds
        for compound in compounds[:10]:  # Limit to prevent rate limiting
            compound_pmids = self.search_pubmed(f'"{compound}"', max_results=50)
            all_pmids.update(compound_pmids)
        
        # Fetch article details
        pmids_list = list(all_pmids)
        literature_results = self.fetch_article_details(pmids_list)
        
        # Calculate novelty scores
        novelty_scores = self.calculate_novelty_scores(compounds, literature_results)
        
        # Analyze literature trends
        literature_trends = self.analyze_literature_trends(literature_results)
        
        # Create visualizations
        self.create_visualizations(novelty_scores, literature_trends)
        
        # Export results
        self.export_results(novelty_scores, literature_trends)
        
        self.logger.info("Comprehensive novelty analysis completed")
        
        return novelty_scores, literature_trends


def load_prioritized_compounds(prioritization_path: str = "results/prioritization/top_drug_candidates.csv") -> List[str]:
    """Load compound names from prioritization results"""
    try:
        df = pd.read_csv(prioritization_path)
        return df['compound_name'].tolist()
    except FileNotFoundError:
        # Return mock compounds if file not found
        return [
            "Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate",
            "Tadalafil", "Sildenafil", "Bisoprolol", "Lisinopril", "Vitamin D3",
            "Testosterone", "Growth Hormone", "IGF-1", "Zoledronic Acid", "Raloxifene"
        ]


def main():
    """Main execution function"""
    # Initialize novelty checker
    checker = NoveltyChecker()
    
    # Load compounds from prioritization results
    compounds = load_prioritized_compounds()
    
    # Run comprehensive analysis
    novelty_scores, literature_trends = checker.run_comprehensive_analysis(compounds)
    
    # Log summary
    high_novelty_count = sum(1 for data in novelty_scores.values() if data['novelty_score'] >= 0.8)
    
    checker.logger.info(f"Novelty analysis complete:")
    checker.logger.info(f"- {len(compounds)} compounds analyzed")
    checker.logger.info(f"- {high_novelty_count} high-novelty compounds identified")
    checker.logger.info(f"- {literature_trends['total_articles']} literature articles analyzed")
    
    return novelty_scores, literature_trends


if __name__ == "__main__":
    import numpy as np  # Import here to avoid dependency issues
    main()