"""
Molecular Structure Visualizer
Handles 2D molecular structure generation and display
"""

import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.gridspec import GridSpec
import numpy as np
from typing import List, Tuple, Dict, Any, Optional

try:
    from rdkit import Chem
    from rdkit.Chem import Draw
    from rdkit.Chem.Draw import rdMolDraw2D
    import io
    from PIL import Image
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False
    print("Warning: RDKit or PIL not available for visualization")

class DrugVisualizer:
    def __init__(self):
        """Initialize the drug visualizer"""
        if not RDKIT_AVAILABLE:
            print("⚠️  Molecular visualization disabled (RDKit/PIL not available)")
        
        # Set matplotlib style
        plt.style.use('default')
        self.figure_size = (15, 10)
        self.mol_size = (300, 300)
    
    def _mol_to_image(self, smiles: str, title: str = "") -> Optional[Image.Image]:
        """
        Convert SMILES string to PIL Image
        
        Args:
            smiles (str): SMILES string
            title (str): Title for the molecule
            
        Returns:
            Optional[Image.Image]: PIL Image or None if failed
        """
        if not RDKIT_AVAILABLE:
            return None
        
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return None
            
            # Create drawer
            drawer = rdMolDraw2D.MolDraw2DCairo(self.mol_size[0], self.mol_size[1])
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            
            # Convert to PIL Image
            img_data = drawer.GetDrawingText()
            img = Image.open(io.BytesIO(img_data))
            
            return img
            
        except Exception as e:
            print(f"Error generating molecule image: {e}")
            return None
    
    def visualize_single_drug(self, smiles: str, drug_name: str = "Unknown") -> None:
        """
        Visualize a single drug structure
        
        Args:
            smiles (str): SMILES string
            drug_name (str): Name of the drug
        """
        if not RDKIT_AVAILABLE:
            print("❌ Visualization not available (missing dependencies)")
            return
        
        try:
            img = self._mol_to_image(smiles, drug_name)
            if img is None:
                print(f"❌ Could not generate structure for {drug_name}")
                return
            
            fig, ax = plt.subplots(1, 1, figsize=(8, 6))
            ax.imshow(img)
            ax.set_title(f"Structure of {drug_name}", fontsize=14, fontweight='bold')
            ax.axis('off')
            
            plt.tight_layout()
            plt.show()
            
        except Exception as e:
            print(f"❌ Error visualizing drug: {e}")
    
    def visualize_drug_and_similar(self, 
                                 query_smiles: str, 
                                 similar_drugs: List[Tuple[Dict[str, Any], float]], 
                                 title: str = "Drug Structures") -> None:
        """
        Visualize query drug and similar drugs in a grid
        
        Args:
            query_smiles (str): Query SMILES string
            similar_drugs (List): List of (drug_data, similarity_score) tuples
            title (str): Overall title for the visualization
        """
        if not RDKIT_AVAILABLE:
            print("❌ Visualization not available (missing dependencies)")
            return
        
        if not similar_drugs:
            print("❌ No similar drugs to visualize")
            return
        
        try:
            # Limit to top 5 similar drugs for better visualization
            similar_drugs = similar_drugs[:5]
            total_drugs = len(similar_drugs) + 1  # +1 for query
            
            # Calculate grid dimensions
            cols = min(3, total_drugs)
            rows = (total_drugs + cols - 1) // cols
            
            fig = plt.figure(figsize=self.figure_size)
            gs = GridSpec(rows, cols, figure=fig, hspace=0.3, wspace=0.2)
            
            # Plot query drug
            ax = fig.add_subplot(gs[0, 0])
            query_img = self._mol_to_image(query_smiles)
            
            if query_img:
                ax.imshow(query_img)
                ax.set_title("Query Structure", fontsize=12, fontweight='bold', color='blue')
            else:
                ax.text(0.5, 0.5, "Invalid\nStructure", ha='center', va='center', 
                       transform=ax.transAxes, fontsize=12)
                ax.set_title("Query Structure", fontsize=12, fontweight='bold', color='red')
            
            ax.axis('off')
            
            # Plot similar drugs
            for i, (drug_data, similarity) in enumerate(similar_drugs):
                row = (i + 1) // cols
                col = (i + 1) % cols
                
                ax = fig.add_subplot(gs[row, col])
                drug_img = self._mol_to_image(drug_data['SMILES'])
                
                if drug_img:
                    ax.imshow(drug_img)
                    title_text = f"{drug_data['DrugName']}\nSimilarity: {similarity:.3f}"
                    ax.set_title(title_text, fontsize=10, fontweight='bold')
                else:
                    ax.text(0.5, 0.5, "Invalid\nStructure", ha='center', va='center', 
                           transform=ax.transAxes, fontsize=10)
                    ax.set_title(f"{drug_data['DrugName']}\n(Invalid)", fontsize=10, color='red')
                
                ax.axis('off')
            
            # Remove empty subplots
            for i in range(total_drugs, rows * cols):
                row = i // cols
                col = i % cols
                fig.delaxes(fig.add_subplot(gs[row, col]))
            
            plt.suptitle(title, fontsize=16, fontweight='bold')
            plt.tight_layout()
            plt.show()
            
        except Exception as e:
            print(f"❌ Error creating visualization: {e}")
    
    def visualize_similarity_comparison(self, 
                                      drug_pairs: List[Tuple[str, str, str, str, float]]) -> None:
        """
        Visualize multiple drug pairs with similarity scores
        
        Args:
            drug_pairs: List of (name1, smiles1, name2, smiles2, similarity) tuples
        """
        if not RDKIT_AVAILABLE:
            print("❌ Visualization not available (missing dependencies)")
            return
        
        if not drug_pairs:
            print("❌ No drug pairs to visualize")
            return
        
        try:
            n_pairs = len(drug_pairs)
            fig, axes = plt.subplots(n_pairs, 2, figsize=(10, 4 * n_pairs))
            
            if n_pairs == 1:
                axes = axes.reshape(1, -1)
            
            for i, (name1, smiles1, name2, smiles2, similarity) in enumerate(drug_pairs):
                # First drug
                img1 = self._mol_to_image(smiles1)
                if img1:
                    axes[i, 0].imshow(img1)
                else:
                    axes[i, 0].text(0.5, 0.5, "Invalid", ha='center', va='center', 
                                   transform=axes[i, 0].transAxes)
                
                axes[i, 0].set_title(name1, fontsize=12, fontweight='bold')
                axes[i, 0].axis('off')
                
                # Second drug
                img2 = self._mol_to_image(smiles2)
                if img2:
                    axes[i, 1].imshow(img2)
                else:
                    axes[i, 1].text(0.5, 0.5, "Invalid", ha='center', va='center', 
                                   transform=axes[i, 1].transAxes)
                
                axes[i, 1].set_title(f"{name2}\nSimilarity: {similarity:.3f}", 
                                    fontsize=12, fontweight='bold')
                axes[i, 1].axis('off')
                
                # Add similarity indicator
                fig.text(0.5, 1 - (i + 0.5) / n_pairs, f"Tanimoto Similarity: {similarity:.3f}", 
                        ha='center', va='center', fontsize=14, fontweight='bold',
                        bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', alpha=0.7))
            
            plt.suptitle("Drug Similarity Comparison", fontsize=16, fontweight='bold')
            plt.tight_layout()
            plt.show()
            
        except Exception as e:
            print(f"❌ Error creating similarity comparison: {e}")
    
    def save_structure(self, smiles: str, filename: str, drug_name: str = "") -> bool:
        """
        Save molecular structure to file
        
        Args:
            smiles (str): SMILES string
            filename (str): Output filename
            drug_name (str): Drug name for title
            
        Returns:
            bool: True if successful, False otherwise
        """
        if not RDKIT_AVAILABLE:
            return False
        
        try:
            img = self._mol_to_image(smiles, drug_name)
            if img is None:
                return False
            
            # Create figure for saving
            fig, ax = plt.subplots(1, 1, figsize=(8, 6))
            ax.imshow(img)
            ax.set_title(f"Structure of {drug_name}" if drug_name else "Molecular Structure", 
                        fontsize=14, fontweight='bold')
            ax.axis('off')
            
            plt.tight_layout()
            plt.savefig(filename, dpi=300, bbox_inches='tight')
            plt.close(fig)
            
            return True
            
        except Exception as e:
            print(f"❌ Error saving structure: {e}")
            return False
    
    def create_similarity_heatmap(self, similarity_matrix: np.ndarray, 
                                drug_names: List[str]) -> None:
        """
        Create a heatmap of drug similarities
        
        Args:
            similarity_matrix (np.ndarray): Matrix of similarity scores
            drug_names (List[str]): List of drug names
        """
        try:
            if similarity_matrix.size == 0:
                print("❌ Empty similarity matrix")
                return
            
            fig, ax = plt.subplots(figsize=(12, 10))
            
            im = ax.imshow(similarity_matrix, cmap='RdYlBu', aspect='auto')
            
            # Set ticks and labels
            ax.set_xticks(range(len(drug_names)))
            ax.set_yticks(range(len(drug_names)))
            ax.set_xticklabels(drug_names, rotation=45, ha='right')
            ax.set_yticklabels(drug_names)
            
            # Add colorbar
            cbar = plt.colorbar(im, ax=ax)
            cbar.set_label('Tanimoto Similarity', rotation=270, labelpad=20)
            
            # Add title
            ax.set_title('Drug Similarity Heatmap', fontsize=16, fontweight='bold', pad=20)
            
            plt.tight_layout()
            plt.show()
            
        except Exception as e:
            print(f"❌ Error creating heatmap: {e}")