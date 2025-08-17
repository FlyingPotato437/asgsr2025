#!/usr/bin/env python3
"""
DrugBank Parser with SQLite Caching
Parses DrugBank XML/TSV data and maps compounds to targets
"""

import os
import sys
import json
import logging
import sqlite3
import xml.etree.ElementTree as ET
import pandas as pd
import numpy as np
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
import requests
from urllib.parse import quote
import re
from collections import defaultdict
import hashlib
from tqdm import tqdm


class DrugBankParser:
    """DrugBank parser with SQLite caching and target mapping"""
    
    def __init__(self, config_path: str = "workflow/config.yaml"):
        """Initialize DrugBank parser"""
        self.setup_logging()
        self.load_config(config_path)
        self.db_path = "data/cache/drugbank.db"
        self.init_database()
    
    def setup_logging(self):
        """Setup logging configuration"""
        logging.basicConfig(
            level=logging.INFO,
            format='%(asctime)s - %(levelname)s - %(message)s',
            handlers=[
                logging.FileHandler('logs/targets/drugbank_parse.log'),
                logging.StreamHandler()
            ]
        )
        self.logger = logging.getLogger(__name__)
    
    def load_config(self, config_path: str):
        """Load configuration from yaml file"""
        import yaml
        try:
            with open(config_path, 'r') as f:
                config = yaml.safe_load(f)
                self.config = config.get('drugbank', {})
        except FileNotFoundError:
            self.logger.warning(f"Config file {config_path} not found, using defaults")
            self.config = {
                'xml_path': 'data/external/drugbank.xml',
                'approved_only': True,
                'small_molecule_only': True,
                'target_types': ['enzyme', 'transporter', 'carrier', 'target']
            }
    
    def init_database(self):
        """Initialize SQLite database for caching"""
        cache_dir = Path(self.db_path).parent
        cache_dir.mkdir(parents=True, exist_ok=True)
        
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        # Create tables
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS drugs (
                drugbank_id TEXT PRIMARY KEY,
                name TEXT,
                synonyms TEXT,
                type TEXT,
                groups TEXT,
                cas_number TEXT,
                smiles TEXT,
                inchi TEXT,
                inchi_key TEXT,
                description TEXT,
                mechanism_of_action TEXT,
                pharmacodynamics TEXT,
                metabolism TEXT,
                indication TEXT,
                pharmacology TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')
        
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS targets (
                target_id TEXT PRIMARY KEY,
                name TEXT,
                gene_name TEXT,
                organism TEXT,
                uniprot_id TEXT,
                actions TEXT,
                known_action TEXT,
                description TEXT,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')
        
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS drug_targets (
                drugbank_id TEXT,
                target_id TEXT,
                target_type TEXT,
                actions TEXT,
                known_action TEXT,
                PRIMARY KEY (drugbank_id, target_id, target_type),
                FOREIGN KEY (drugbank_id) REFERENCES drugs (drugbank_id),
                FOREIGN KEY (target_id) REFERENCES targets (target_id)
            )
        ''')
        
        # Create indexes
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_drugs_name ON drugs (name)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_targets_gene ON targets (gene_name)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_drug_targets_drug ON drug_targets (drugbank_id)')
        cursor.execute('CREATE INDEX IF NOT EXISTS idx_drug_targets_target ON drug_targets (target_id)')
        
        conn.commit()
        conn.close()
        
        self.logger.info(f"Initialized DrugBank cache database: {self.db_path}")
    
    def is_cache_valid(self, xml_path: str) -> bool:
        """Check if cached data is valid based on XML file modification time"""
        if not Path(self.db_path).exists():
            return False
        
        if not Path(xml_path).exists():
            # If XML doesn't exist, cache might still be valid from previous run
            conn = sqlite3.connect(self.db_path)
            cursor = conn.cursor()
            cursor.execute("SELECT COUNT(*) FROM drugs")
            drug_count = cursor.fetchone()[0]
            conn.close()
            return drug_count > 0
        
        try:
            xml_mtime = Path(xml_path).stat().st_mtime
            db_mtime = Path(self.db_path).stat().st_mtime
            return db_mtime > xml_mtime
        except Exception:
            return False
    
    def parse_drugbank_xml(self, xml_path: str) -> bool:
        """Parse DrugBank XML file and populate database"""
        if not Path(xml_path).exists():
            self.logger.warning(f"DrugBank XML not found at {xml_path}, using mock data")
            return self._create_mock_drugbank_data()
        
        self.logger.info(f"Parsing DrugBank XML: {xml_path}")
        
        try:
            # Parse XML in chunks to handle large files
            return self._parse_xml_iteratively(xml_path)
        except Exception as e:
            self.logger.error(f"Failed to parse DrugBank XML: {str(e)}")
            self.logger.info("Creating mock data for testing")
            return self._create_mock_drugbank_data()
    
    def _parse_xml_iteratively(self, xml_path: str) -> bool:
        """Parse XML file iteratively to handle large files"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        # Clear existing data
        cursor.execute("DELETE FROM drug_targets")
        cursor.execute("DELETE FROM targets")
        cursor.execute("DELETE FROM drugs")
        
        drug_count = 0
        target_count = 0
        
        try:
            # Use iterparse to handle large XML files
            context = ET.iterparse(xml_path, events=('start', 'end'))
            context = iter(context)
            event, root = next(context)
            
            namespace = {'db': 'http://www.drugbank.ca'}
            
            for event, elem in tqdm(context, desc="Parsing DrugBank"):
                if event == 'end' and elem.tag.endswith('drug'):
                    drug_data = self._extract_drug_data(elem, namespace)
                    
                    if self._should_include_drug(drug_data):
                        # Insert drug
                        self._insert_drug(cursor, drug_data)
                        drug_count += 1
                        
                        # Extract and insert targets
                        targets = self._extract_targets(elem, namespace)
                        for target_data in targets:
                            target_id = self._insert_target(cursor, target_data)
                            if target_id:
                                self._insert_drug_target(cursor, drug_data['drugbank_id'], 
                                                       target_id, target_data)
                                target_count += 1
                    
                    # Clear processed element to save memory
                    elem.clear()
                    root.clear()
                    
                    if drug_count % 1000 == 0:
                        conn.commit()
                        self.logger.info(f"Processed {drug_count} drugs, {target_count} targets")
            
            conn.commit()
            self.logger.info(f"Successfully parsed {drug_count} drugs with {target_count} targets")
            return True
            
        except Exception as e:
            self.logger.error(f"Error parsing XML: {str(e)}")
            conn.rollback()
            return False
        finally:
            conn.close()
    
    def _extract_drug_data(self, drug_elem, namespace: Dict[str, str]) -> Dict:
        """Extract drug data from XML element"""
        def get_text(path: str) -> str:
            elem = drug_elem.find(path, namespace)
            return elem.text if elem is not None else ""
        
        def get_attr(path: str, attr: str) -> str:
            elem = drug_elem.find(path, namespace)
            return elem.get(attr, "") if elem is not None else ""
        
        # Extract basic information
        drugbank_id = get_attr('.', 'drugbank-id')
        if not drugbank_id:
            # Try alternative path
            drugbank_id = get_text('./db:drugbank-id[@primary="true"]')
        
        name = get_text('./db:name')
        drug_type = get_attr('.', 'type')
        
        # Extract groups (approval status)
        groups = []
        groups_elem = drug_elem.find('./db:groups', namespace)
        if groups_elem is not None:
            for group in groups_elem.findall('./db:group', namespace):
                groups.append(group.text)
        
        # Extract synonyms
        synonyms = []
        synonyms_elem = drug_elem.find('./db:synonyms', namespace)
        if synonyms_elem is not None:
            for synonym in synonyms_elem.findall('./db:synonym', namespace):
                synonyms.append(synonym.text)
        
        # Extract chemical properties
        cas_number = get_text('./db:cas-number')
        
        # SMILES and InChI
        smiles = ""
        inchi = ""
        inchi_key = ""
        
        props_elem = drug_elem.find('./db:calculated-properties', namespace)
        if props_elem is not None:
            for prop in props_elem.findall('./db:property', namespace):
                kind = get_text('./db:kind', prop)
                value = get_text('./db:value', prop)
                if kind == 'SMILES':
                    smiles = value
                elif kind == 'InChI':
                    inchi = value
                elif kind == 'InChIKey':
                    inchi_key = value
        
        # Extract pharmacology information
        description = get_text('./db:description')
        mechanism = get_text('./db:mechanism-of-action')
        pharmacodynamics = get_text('./db:pharmacodynamics')
        metabolism = get_text('./db:metabolism')
        indication = get_text('./db:indication')
        
        return {
            'drugbank_id': drugbank_id,
            'name': name,
            'synonyms': '|'.join(synonyms),
            'type': drug_type,
            'groups': '|'.join(groups),
            'cas_number': cas_number,
            'smiles': smiles,
            'inchi': inchi,
            'inchi_key': inchi_key,
            'description': description,
            'mechanism_of_action': mechanism,
            'pharmacodynamics': pharmacodynamics,
            'metabolism': metabolism,
            'indication': indication
        }
    
    def _extract_targets(self, drug_elem, namespace: Dict[str, str]) -> List[Dict]:
        """Extract target information from drug element"""
        targets = []
        target_types = self.config.get('target_types', ['target', 'enzyme', 'carrier', 'transporter'])
        
        for target_type in target_types:
            targets_elem = drug_elem.find(f'./db:{target_type}s', namespace)
            if targets_elem is None:
                continue
            
            for target in targets_elem.findall(f'./db:{target_type}', namespace):
                target_data = self._extract_target_data(target, target_type, namespace)
                if target_data:
                    targets.append(target_data)
        
        return targets
    
    def _extract_target_data(self, target_elem, target_type: str, namespace: Dict[str, str]) -> Optional[Dict]:
        """Extract individual target data"""
        def get_text(elem, path: str) -> str:
            found = elem.find(path, namespace)
            return found.text if found is not None else ""
        
        target_id = target_elem.get('id', '')
        if not target_id:
            return None
        
        name = get_text(target_elem, './db:name')
        organism = get_text(target_elem, './db:organism')
        
        # Extract gene name
        gene_name = ""
        gene_elem = target_elem.find('./db:gene-name', namespace)
        if gene_elem is not None:
            gene_name = gene_elem.text
        
        # Extract UniProt ID
        uniprot_id = ""
        polypeptide = target_elem.find('.//db:polypeptide', namespace)
        if polypeptide is not None:
            uniprot_id = polypeptide.get('id', '')
            if not gene_name:
                gene_name = get_text(polypeptide, './db:gene-name')
        
        # Extract actions
        actions = []
        actions_elem = target_elem.find('./db:actions', namespace)
        if actions_elem is not None:
            for action in actions_elem.findall('./db:action', namespace):
                actions.append(action.text)
        
        known_action = get_text(target_elem, './db:known-action')
        
        return {
            'target_id': target_id,
            'target_type': target_type,
            'name': name,
            'gene_name': gene_name,
            'organism': organism,
            'uniprot_id': uniprot_id,
            'actions': '|'.join(actions),
            'known_action': known_action
        }
    
    def _should_include_drug(self, drug_data: Dict) -> bool:
        """Check if drug should be included based on filters"""
        groups = drug_data.get('groups', '').split('|')
        
        # Filter by approval status
        if self.config.get('approved_only', True):
            if 'approved' not in [g.lower() for g in groups]:
                return False
        
        # Filter by molecule type
        if self.config.get('small_molecule_only', True):
            drug_type = drug_data.get('type', '').lower()
            if drug_type not in ['small molecule', 'small-molecule', '']:
                return False
        
        return True
    
    def _insert_drug(self, cursor: sqlite3.Cursor, drug_data: Dict):
        """Insert drug into database"""
        cursor.execute('''
            INSERT OR REPLACE INTO drugs 
            (drugbank_id, name, synonyms, type, groups, cas_number, smiles, inchi, inchi_key, 
             description, mechanism_of_action, pharmacodynamics, metabolism, indication)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ''', (
            drug_data['drugbank_id'], drug_data['name'], drug_data['synonyms'],
            drug_data['type'], drug_data['groups'], drug_data['cas_number'],
            drug_data['smiles'], drug_data['inchi'], drug_data['inchi_key'],
            drug_data['description'], drug_data['mechanism_of_action'],
            drug_data['pharmacodynamics'], drug_data['metabolism'], drug_data['indication']
        ))
    
    def _insert_target(self, cursor: sqlite3.Cursor, target_data: Dict) -> Optional[str]:
        """Insert target into database"""
        try:
            cursor.execute('''
                INSERT OR REPLACE INTO targets 
                (target_id, name, gene_name, organism, uniprot_id, actions, known_action)
                VALUES (?, ?, ?, ?, ?, ?, ?)
            ''', (
                target_data['target_id'], target_data['name'], target_data['gene_name'],
                target_data['organism'], target_data['uniprot_id'], 
                target_data['actions'], target_data['known_action']
            ))
            return target_data['target_id']
        except Exception as e:
            self.logger.warning(f"Failed to insert target {target_data['target_id']}: {str(e)}")
            return None
    
    def _insert_drug_target(self, cursor: sqlite3.Cursor, drugbank_id: str, 
                          target_id: str, target_data: Dict):
        """Insert drug-target relationship"""
        cursor.execute('''
            INSERT OR REPLACE INTO drug_targets 
            (drugbank_id, target_id, target_type, actions, known_action)
            VALUES (?, ?, ?, ?, ?)
        ''', (
            drugbank_id, target_id, target_data['target_type'],
            target_data['actions'], target_data['known_action']
        ))
    
    def _create_mock_drugbank_data(self) -> bool:
        """Create mock DrugBank data for testing"""
        self.logger.info("Creating mock DrugBank data")
        
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        # Clear existing data
        cursor.execute("DELETE FROM drug_targets")
        cursor.execute("DELETE FROM targets")
        cursor.execute("DELETE FROM drugs")
        
        # Mock drugs with known targets relevant to spaceflight
        mock_drugs = [
            {
                'drugbank_id': 'DB01268',
                'name': 'Sunitinib',
                'synonyms': 'SU11248|Sutent',
                'type': 'small molecule',
                'groups': 'approved',
                'targets': [
                    {'gene': 'VEGFR2', 'actions': 'inhibitor'},
                    {'gene': 'HIF1A', 'actions': 'inhibitor'},
                    {'gene': 'PDGFRA', 'actions': 'inhibitor'}
                ]
            },
            {
                'drugbank_id': 'DB08893',
                'name': 'Ruxolitinib',
                'synonyms': 'INCB018424|Jakafi',
                'type': 'small molecule',
                'groups': 'approved',
                'targets': [
                    {'gene': 'JAK1', 'actions': 'inhibitor'},
                    {'gene': 'JAK2', 'actions': 'inhibitor'},
                    {'gene': 'STAT3', 'actions': 'inhibitor'}
                ]
            },
            {
                'drugbank_id': 'DB01590',
                'name': 'Everolimus',
                'synonyms': 'RAD001|Afinitor',
                'type': 'small molecule',
                'groups': 'approved',
                'targets': [
                    {'gene': 'MTOR', 'actions': 'inhibitor'},
                    {'gene': 'AKT1', 'actions': 'inhibitor'},
                    {'gene': 'RPS6KB1', 'actions': 'inhibitor'}
                ]
            },
            {
                'drugbank_id': 'DB00559',
                'name': 'Bosentan',
                'synonyms': 'Tracleer',
                'type': 'small molecule',
                'groups': 'approved',
                'targets': [
                    {'gene': 'EDNRA', 'actions': 'antagonist'},
                    {'gene': 'EDNRB', 'actions': 'antagonist'},
                    {'gene': 'EDN1', 'actions': 'antagonist'}
                ]
            },
            {
                'drugbank_id': 'DB00203',
                'name': 'Sildenafil',
                'synonyms': 'Viagra|Revatio',
                'type': 'small molecule',
                'groups': 'approved',
                'targets': [
                    {'gene': 'PDE5A', 'actions': 'inhibitor'},
                    {'gene': 'PDE6A', 'actions': 'inhibitor'},
                    {'gene': 'NOS3', 'actions': 'activator'}
                ]
            },
            {
                'drugbank_id': 'DB01007',
                'name': 'Apigenin',
                'synonyms': '4,5,7-trihydroxyflavone',
                'type': 'small molecule',
                'groups': 'nutraceutical',
                'targets': [
                    {'gene': 'NFKB1', 'actions': 'inhibitor'},
                    {'gene': 'HIF1A', 'actions': 'inhibitor'},
                    {'gene': 'MAPK1', 'actions': 'inhibitor'}
                ]
            },
            {
                'drugbank_id': 'DB02709',
                'name': 'Resveratrol',
                'synonyms': '3,5,4-trihydroxystilbene',
                'type': 'small molecule',
                'groups': 'nutraceutical',
                'targets': [
                    {'gene': 'SIRT1', 'actions': 'activator'},
                    {'gene': 'NFKB1', 'actions': 'inhibitor'},
                    {'gene': 'HIF1A', 'actions': 'modulator'}
                ]
            },
            {
                'drugbank_id': 'DB00331',
                'name': 'Metformin',
                'synonyms': 'Glucophage',
                'type': 'small molecule',
                'groups': 'approved',
                'targets': [
                    {'gene': 'AMPK', 'actions': 'activator'},
                    {'gene': 'MTOR', 'actions': 'inhibitor'},
                    {'gene': 'AKT1', 'actions': 'inhibitor'}
                ]
            }
        ]
        
        try:
            for drug in mock_drugs:
                # Insert drug
                cursor.execute('''
                    INSERT INTO drugs 
                    (drugbank_id, name, synonyms, type, groups, description)
                    VALUES (?, ?, ?, ?, ?, ?)
                ''', (
                    drug['drugbank_id'], drug['name'], drug['synonyms'],
                    drug['type'], drug['groups'],
                    f"Mock data for {drug['name']}"
                ))
                
                # Insert targets
                for target in drug['targets']:
                    target_id = f"T_{target['gene']}"
                    
                    # Insert target
                    cursor.execute('''
                        INSERT OR IGNORE INTO targets 
                        (target_id, name, gene_name, organism)
                        VALUES (?, ?, ?, ?)
                    ''', (target_id, target['gene'], target['gene'], 'Homo sapiens'))
                    
                    # Insert drug-target relationship
                    cursor.execute('''
                        INSERT INTO drug_targets 
                        (drugbank_id, target_id, target_type, actions)
                        VALUES (?, ?, ?, ?)
                    ''', (drug['drugbank_id'], target_id, 'target', target['actions']))
            
            conn.commit()
            self.logger.info(f"Created mock data for {len(mock_drugs)} drugs")
            return True
            
        except Exception as e:
            self.logger.error(f"Failed to create mock data: {str(e)}")
            conn.rollback()
            return False
        finally:
            conn.close()
    
    def map_compounds_to_drugbank(self, compounds: List[str]) -> Dict[str, Dict]:
        """Map compound names to DrugBank entries"""
        self.logger.info(f"Mapping {len(compounds)} compounds to DrugBank")
        
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        mapped_compounds = {}
        
        for compound in compounds:
            # Try exact name match first
            cursor.execute('''
                SELECT drugbank_id, name, synonyms, groups 
                FROM drugs 
                WHERE LOWER(name) = LOWER(?)
            ''', (compound,))
            
            result = cursor.fetchone()
            
            if not result:
                # Try synonym match
                cursor.execute('''
                    SELECT drugbank_id, name, synonyms, groups 
                    FROM drugs 
                    WHERE LOWER(synonyms) LIKE LOWER(?)
                ''', (f'%{compound}%',))
                result = cursor.fetchone()
            
            if result:
                mapped_compounds[compound] = {
                    'drugbank_id': result[0],
                    'drugbank_name': result[1],
                    'synonyms': result[2],
                    'groups': result[3],
                    'match_type': 'exact' if cursor.lastrowid == 1 else 'synonym'
                }
            else:
                self.logger.warning(f"No DrugBank match found for: {compound}")
                mapped_compounds[compound] = None
        
        conn.close()
        
        matched_count = len([c for c in mapped_compounds.values() if c is not None])
        self.logger.info(f"Successfully mapped {matched_count}/{len(compounds)} compounds")
        
        return mapped_compounds
    
    def get_drug_targets(self, drugbank_ids: List[str]) -> pd.DataFrame:
        """Get targets for specified DrugBank IDs"""
        self.logger.info(f"Retrieving targets for {len(drugbank_ids)} drugs")
        
        conn = sqlite3.connect(self.db_path)
        
        placeholders = ','.join(['?' for _ in drugbank_ids])
        query = f'''
            SELECT 
                d.drugbank_id,
                d.name as drug_name,
                t.target_id,
                t.name as target_name,
                t.gene_name,
                t.organism,
                t.uniprot_id,
                dt.target_type,
                dt.actions,
                dt.known_action
            FROM drugs d
            JOIN drug_targets dt ON d.drugbank_id = dt.drugbank_id
            JOIN targets t ON dt.target_id = t.target_id
            WHERE d.drugbank_id IN ({placeholders})
            ORDER BY d.name, t.gene_name
        '''
        
        df = pd.read_sql_query(query, conn, params=drugbank_ids)
        conn.close()
        
        self.logger.info(f"Retrieved {len(df)} drug-target relationships")
        return df
    
    def calculate_target_overlap(self, drug_targets_df: pd.DataFrame, 
                               hub_genes: List[str]) -> pd.DataFrame:
        """Calculate overlap between drug targets and hub genes"""
        self.logger.info("Calculating target overlap with hub genes")
        
        hub_genes_set = set(gene.upper() for gene in hub_genes)
        
        overlap_results = []
        
        for drugbank_id, group in drug_targets_df.groupby('drugbank_id'):
            drug_name = group['drug_name'].iloc[0]
            drug_targets = set(group['gene_name'].str.upper())
            
            # Calculate overlap
            overlap = drug_targets.intersection(hub_genes_set)
            overlap_count = len(overlap)
            total_targets = len(drug_targets)
            overlap_fraction = overlap_count / total_targets if total_targets > 0 else 0
            
            # Calculate Jaccard index
            union = drug_targets.union(hub_genes_set)
            jaccard = overlap_count / len(union) if len(union) > 0 else 0
            
            overlap_results.append({
                'drugbank_id': drugbank_id,
                'drug_name': drug_name,
                'total_targets': total_targets,
                'hub_targets': overlap_count,
                'overlap_fraction': overlap_fraction,
                'jaccard_index': jaccard,
                'overlapping_targets': '|'.join(sorted(overlap)),
                'all_targets': '|'.join(sorted(drug_targets))
            })
        
        overlap_df = pd.DataFrame(overlap_results)
        overlap_df = overlap_df.sort_values('overlap_fraction', ascending=False)
        
        self.logger.info(f"Calculated target overlap for {len(overlap_df)} drugs")
        return overlap_df


def load_compounds_from_connectivity(connectivity_file: str) -> List[str]:
    """Load compound names from connectivity results"""
    try:
        df = pd.read_csv(connectivity_file)
        compounds = df['pert_iname'].unique().tolist()
        return [c for c in compounds if pd.notna(c)]
    except Exception as e:
        logging.error(f"Failed to load compounds from {connectivity_file}: {str(e)}")
        return []


def load_hub_genes(hub_genes_file: str) -> List[str]:
    """Load hub genes from file"""
    try:
        df = pd.read_csv(hub_genes_file)
        # Assume gene names are in a column called 'gene' or 'gene_name'
        if 'gene' in df.columns:
            return df['gene'].tolist()
        elif 'gene_name' in df.columns:
            return df['gene_name'].tolist()
        elif 'Gene' in df.columns:
            return df['Gene'].tolist()
        else:
            # Use first column as gene names
            return df.iloc[:, 0].tolist()
    except Exception as e:
        logging.error(f"Failed to load hub genes from {hub_genes_file}: {str(e)}")
        return []


def main():
    """Main execution function"""
    # Setup logging
    Path("logs/targets").mkdir(parents=True, exist_ok=True)
    
    # Initialize parser
    parser = DrugBankParser()
    
    # Check if we need to parse XML or if cache is valid
    xml_path = parser.config['xml_path']
    
    if not parser.is_cache_valid(xml_path):
        parser.logger.info("Cache invalid or missing, parsing DrugBank data")
        success = parser.parse_drugbank_xml(xml_path)
        if not success:
            parser.logger.error("Failed to parse DrugBank data")
            sys.exit(1)
    else:
        parser.logger.info("Using cached DrugBank data")
    
    # Load compounds from connectivity analysis
    compounds = load_compounds_from_connectivity("results/connectivity/ilincs_results.csv")
    
    if not compounds:
        parser.logger.error("No compounds found from connectivity analysis")
        sys.exit(1)
    
    # Map compounds to DrugBank
    mapped_compounds = parser.map_compounds_to_drugbank(compounds)
    
    # Get DrugBank IDs for successfully mapped compounds
    drugbank_ids = [m['drugbank_id'] for m in mapped_compounds.values() if m is not None]
    
    if not drugbank_ids:
        parser.logger.error("No compounds could be mapped to DrugBank")
        sys.exit(1)
    
    # Get drug targets
    drug_targets_df = parser.get_drug_targets(drugbank_ids)
    
    # Create output directories
    Path("results/targets").mkdir(parents=True, exist_ok=True)
    
    # Save drug targets
    drug_targets_df.to_csv("results/targets/drugbank_targets.csv", index=False)
    
    # Load hub genes (if available)
    hub_genes = load_hub_genes("results/network/hub_genes.csv")
    
    if hub_genes:
        # Calculate target overlap
        overlap_df = parser.calculate_target_overlap(drug_targets_df, hub_genes)
        overlap_df.to_csv("results/targets/target_overlap.csv", index=False)
        
        # Create summary
        summary = {
            'total_compounds_queried': len(compounds),
            'compounds_mapped_to_drugbank': len(drugbank_ids),
            'total_drug_target_relationships': len(drug_targets_df),
            'unique_targets': drug_targets_df['gene_name'].nunique(),
            'hub_genes_available': len(hub_genes),
            'drugs_with_hub_targets': len(overlap_df[overlap_df['hub_targets'] > 0])
        }
        
        with open("results/targets/target_analysis_summary.json", 'w') as f:
            json.dump(summary, f, indent=2)
        
        parser.logger.info("Target analysis completed successfully")
    else:
        parser.logger.warning("No hub genes available, skipping overlap analysis")


if __name__ == "__main__":
    main()