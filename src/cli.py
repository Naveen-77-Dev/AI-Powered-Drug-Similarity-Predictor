"""
Command Line Interface for Drug Similarity Predictor
Handles user interactions and coordinates between modules
"""

import click
import sys
import os
from pathlib import Path

from .data_handler import DrugDataHandler
from .similarity import SimilarityEngine
from .visualizer import DrugVisualizer

class DrugCLI:
    def __init__(self):
        """Initialize the CLI with required components"""
        self.data_path = Path("data/drugs.csv")
        self.data_handler = None
        self.similarity_engine = None
        self.visualizer = None
        self._initialize_components()
    
    def _initialize_components(self):
        """Initialize all components and handle errors"""
        try:
            # Check if data file exists
            if not self.data_path.exists():
                click.echo(f"❌ Error: Dataset file '{self.data_path}' not found!")
                click.echo("Please ensure the drugs.csv file is in the data/ directory.")
                sys.exit(1)
            
            # Initialize components
            self.data_handler = DrugDataHandler(str(self.data_path))
            self.similarity_engine = SimilarityEngine(self.data_handler)
            self.visualizer = DrugVisualizer()
            
            click.echo("✅ Drug Similarity Predictor initialized successfully!")
            click.echo(f"📊 Loaded {len(self.data_handler.df)} drugs from database\n")
            
        except ImportError as e:
            click.echo(f"❌ Error: Missing required library - {e}")
            click.echo("Please install all dependencies: pip install -r requirements.txt")
            sys.exit(1)
        except Exception as e:
            click.echo(f"❌ Error initializing application: {e}")
            sys.exit(1)
    
    def display_drug_info(self, drug_data):
        """Display detailed drug information"""
        click.echo("=" * 60)
        click.echo(f"🔍 DRUG INFORMATION")
        click.echo("=" * 60)
        click.echo(f"Name: {drug_data['DrugName']}")
        click.echo(f"SMILES: {drug_data['SMILES']}")
        click.echo(f"Composition: {drug_data['Composition']}")
        click.echo(f"Usage: {drug_data['Usage']}")
        click.echo(f"Side Effects: {drug_data['SideEffects']}")
        click.echo(f"Alternatives: {drug_data['Alternatives']}")
        click.echo("=" * 60)
    
    def display_similar_drugs(self, similar_drugs, query_name="Unknown"):
        """Display similar drugs with similarity scores"""
        click.echo("\n" + "=" * 60)
        click.echo(f"🔬 SIMILAR DRUGS TO '{query_name}'")
        click.echo("=" * 60)
        
        for i, (drug_data, similarity) in enumerate(similar_drugs, 1):
            click.echo(f"\n{i}. {drug_data['DrugName']}")
            click.echo(f"   Similarity Score: {similarity:.3f}")
            click.echo(f"   SMILES: {drug_data['SMILES']}")
            click.echo(f"   Usage: {drug_data['Usage']}")
            click.echo(f"   Composition: {drug_data['Composition']}")
        
        click.echo("=" * 60)
    
    def process_query(self, query, show_viz=True):
        """Process user query and return results"""
        try:
            # Check if query is a drug name in database
            drug_data = self.data_handler.find_drug_by_name(query)
            
            if drug_data is not None:
                # Drug found in database
                self.display_drug_info(drug_data)
                
                # Find similar drugs
                similar_drugs = self.similarity_engine.find_similar_drugs(
                    drug_data['SMILES'], top_k=3
                )
                
                if similar_drugs:
                    self.display_similar_drugs(similar_drugs, drug_data['DrugName'])
                
                # Show visualization
                if show_viz:
                    self.visualizer.visualize_drug_and_similar(
                        drug_data['SMILES'], 
                        similar_drugs, 
                        title=f"Structure of {drug_data['DrugName']} and Similar Drugs"
                    )
                
                return True
            
            else:
                # Not found by name, try as SMILES string
                if self.similarity_engine.validate_smiles(query):
                    click.echo(f"🧪 Processing SMILES: {query}")
                    
                    # Find similar drugs using SMILES
                    similar_drugs = self.similarity_engine.find_similar_drugs(query, top_k=5)
                    
                    if similar_drugs:
                        click.echo(f"\n❓ Drug not found in database, but here are similar structures:")
                        self.display_similar_drugs(similar_drugs, "Input SMILES")
                        
                        # Show visualization
                        if show_viz:
                            self.visualizer.visualize_drug_and_similar(
                                query, 
                                similar_drugs, 
                                title="Input Structure and Similar Drugs"
                            )
                    else:
                        click.echo("❌ No similar drugs found in database.")
                    
                    return True
                else:
                    click.echo(f"❌ '{query}' is not a valid drug name or SMILES string.")
                    click.echo("💡 Try using a different drug name or valid SMILES notation.")
                    return False
        
        except Exception as e:
            click.echo(f"❌ Error processing query: {e}")
            return False

@click.command()
@click.option('--query', '-q', help='Drug name or SMILES string to search')
@click.option('--no-viz', is_flag=True, help='Skip molecular visualization')
@click.option('--list-drugs', is_flag=True, help='List all available drugs')
def main(query, no_viz, list_drugs):
    """
    AI-powered Drug Similarity Predictor
    
    Find similar drugs using molecular fingerprints and machine learning.
    """
    
    # Display header
    click.echo("\n" + "=" * 60)
    click.echo("🧬 AI-POWERED DRUG SIMILARITY PREDICTOR")
    click.echo("=" * 60)
    
    # Initialize CLI
    cli = DrugCLI()
    
    # Handle list drugs option
    if list_drugs:
        drugs = cli.data_handler.get_all_drug_names()
        click.echo(f"\n📋 Available drugs in database ({len(drugs)} total):")
        click.echo("-" * 40)
        for i, drug in enumerate(drugs, 1):
            click.echo(f"{i:2d}. {drug}")
        click.echo("")
        return
    
    # Handle direct query option
    if query:
        cli.process_query(query, show_viz=not no_viz)
        return
    
    # Interactive mode
    click.echo("\n💡 Usage:")
    click.echo("  • Enter a drug name (e.g., 'Aspirin', 'Ibuprofen')")
    click.echo("  • Enter a SMILES string (e.g., 'CC(=O)OC1=CC=CC=C1C(=O)O')")
    click.echo("  • Type 'help' for more options")
    click.echo("  • Type 'quit' to exit")
    
    while True:
        try:
            click.echo("\n" + "-" * 60)
            user_input = click.prompt("🔍 Enter Drug Name or SMILES").strip()
            
            if user_input.lower() in ['quit', 'exit', 'q']:
                click.echo("👋 Thank you for using Drug Similarity Predictor!")
                break
            elif user_input.lower() in ['help', 'h']:
                click.echo("\n📖 Help:")
                click.echo("  Commands:")
                click.echo("    help     - Show this help message")
                click.echo("    list     - List all available drugs")
                click.echo("    quit     - Exit the application")
                click.echo("\n  Examples:")
                click.echo("    Aspirin")
                click.echo("    CC(=O)OC1=CC=CC=C1C(=O)O")
                continue
            elif user_input.lower() in ['list', 'ls']:
                drugs = cli.data_handler.get_all_drug_names()
                click.echo(f"\n📋 Available drugs ({len(drugs)} total):")
                for i, drug in enumerate(drugs, 1):
                    click.echo(f"  {i:2d}. {drug}")
                continue
            elif user_input == '':
                click.echo("❓ Please enter a drug name or SMILES string.")
                continue
            
            # Process the query
            cli.process_query(user_input, show_viz=not no_viz)
            
        except (KeyboardInterrupt, EOFError):
            click.echo("\n\n👋 Thank you for using Drug Similarity Predictor!")
            break
        except Exception as e:
            click.echo(f"❌ Unexpected error: {e}")

if __name__ == "__main__":
    main()