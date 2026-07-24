"""
Similarity Engine for Drug Comparison
Handles molecular fingerprinting and similarity calculations
"""

import numpy as np
from typing import List, Tuple, Optional, Dict, Any
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics.pairwise import pairwise_distances

try:
    from rdkit import Chem
    from rdkit.Chem import DataStructs
    from rdkit.Chem import rdMolDescriptors
    from rdkit import RDLogger
    RDLogger.DisableLog('rdApp.*')  # Disable RDKit warnings
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False
    print("Warning: RDKit not available. Please install: conda install -c conda-forge rdkit")

class SimilarityEngine:
    def __init__(self, data_handler):
        """
        Initialize the similarity engine
        
        Args:
            data_handler: DrugDataHandler instance
        """
        if not RDKIT_AVAILABLE:
            raise ImportError("RDKit is required for similarity calculations")
        
        self.data_handler = data_handler
        self.fingerprints = []
        self.drug_indices = []
        self.knn_model = None
        self._prepare_fingerprints()
    
    def _prepare_fingerprints(self) -> None:
        """Prepare molecular fingerprints for all drugs in the database"""
        try:
            all_drugs = self.data_handler.get_all_drugs()
            self.fingerprints = []
            self.drug_indices = []
            
            print("🔬 Generating molecular fingerprints...")
            
            for idx, row in all_drugs.iterrows():
                smiles = row['SMILES']
                fingerprint = self._generate_fingerprint(smiles)
                
                if fingerprint is not None:
                    self.fingerprints.append(fingerprint)
                    self.drug_indices.append(idx)
            
            if self.fingerprints:
                # Convert to numpy array
                self.fingerprints = np.array(self.fingerprints)
                
                # Initialize KNN model
                self.knn_model = NearestNeighbors(
                    n_neighbors=min(10, len(self.fingerprints)),
                    metric='jaccard'
                )
                self.knn_model.fit(self.fingerprints)
                
                print(f"✅ Generated fingerprints for {len(self.fingerprints)} drugs")
            else:
                print("⚠️ No valid fingerprints generated")
                
        except Exception as e:
            print(f"❌ Error preparing fingerprints: {e}")
            raise
    
    def _generate_fingerprint(self, smiles: str) -> Optional[np.ndarray]:
        """
        Generate molecular fingerprint from SMILES string
        
        Args:
            smiles (str): SMILES string
            
        Returns:
            Optional[np.ndarray]: Fingerprint array or None if invalid
        """
        try:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return None
            
            # Generate Morgan fingerprint (ECFP)
            fingerprint = rdMolDescriptors.GetMorganFingerprintAsBitVect(
                mol, radius=2, nBits=1024
            )
            
            # Convert to numpy array
            fp_array = np.zeros((1024,))
            DataStructs.ConvertToNumpyArray(fingerprint, fp_array)
            
            return fp_array
            
        except Exception:
            return None
    
    def validate_smiles(self, smiles: str) -> bool:
        """
        Validate if a SMILES string is chemically valid
        
        Args:
            smiles (str): SMILES string to validate
            
        Returns:
            bool: True if valid, False otherwise
        """
        try:
            mol = Chem.MolFromSmiles(smiles)
            return mol is not None
        except Exception:
            return False
    
    def calculate_tanimoto_similarity(self, smiles1: str, smiles2: str) -> float:
        """
        Calculate Tanimoto similarity between two SMILES strings
        
        Args:
            smiles1 (str): First SMILES string
            smiles2 (str): Second SMILES string
            
        Returns:
            float: Tanimoto similarity coefficient (0-1)
        """
        try:
            fp1 = self._generate_fingerprint(smiles1)
            fp2 = self._generate_fingerprint(smiles2)
            
            if fp1 is None or fp2 is None:
                return 0.0
            
            # Calculate Jaccard similarity (equivalent to Tanimoto for binary vectors)
            intersection = np.logical_and(fp1, fp2).sum()
            union = np.logical_or(fp1, fp2).sum()
            
            if union == 0:
                return 1.0 if intersection == 0 else 0.0
            
            return intersection / union
            
        except Exception:
            return 0.0
    
    def find_similar_drugs(self, query_smiles: str, top_k: int = 5) -> List[Tuple[Dict[str, Any], float]]:
        """
        Find the most similar drugs to a given SMILES string
        
        Args:
            query_smiles (str): Query SMILES string
            top_k (int): Number of similar drugs to return
            
        Returns:
            List[Tuple[Dict, float]]: List of (drug_data, similarity_score) tuples
        """
        try:
            if not self.validate_smiles(query_smiles):
                return []
            
            if self.knn_model is None or len(self.fingerprints) == 0:
                return []
            
            # Generate fingerprint for query
            query_fp = self._generate_fingerprint(query_smiles)
            if query_fp is None:
                return []
            
            query_fp = query_fp.reshape(1, -1)
            
            # Find nearest neighbors
            n_neighbors = min(top_k + 1, len(self.fingerprints))  # +1 in case query is in database
            distances, indices = self.knn_model.kneighbors(query_fp, n_neighbors=n_neighbors)
            
            similar_drugs = []
            all_drugs = self.data_handler.get_all_drugs()
            
            for i, (distance, idx) in enumerate(zip(distances[0], indices[0])):
                drug_idx = self.drug_indices[idx]
                drug_data = all_drugs.iloc[drug_idx].to_dict()
                
                # Skip if it's the exact same drug
                if drug_data['SMILES'] == query_smiles:
                    continue
                
                # Convert Jaccard distance to similarity
                similarity = 1 - distance
                
                similar_drugs.append((drug_data, similarity))
                
                if len(similar_drugs) >= top_k:
                    break
            
            # Sort by similarity (descending)
            similar_drugs.sort(key=lambda x: x[1], reverse=True)
            
            return similar_drugs
            
        except Exception as e:
            print(f"❌ Error finding similar drugs: {e}")
            return []
    
    def find_similar_by_name(self, drug_name: str, top_k: int = 5) -> List[Tuple[Dict[str, Any], float]]:
        """
        Find similar drugs by drug name
        
        Args:
            drug_name (str): Name of the drug
            top_k (int): Number of similar drugs to return
            
        Returns:
            List[Tuple[Dict, float]]: List of (drug_data, similarity_score) tuples
        """
        drug_data = self.data_handler.find_drug_by_name(drug_name)
        if drug_data is None:
            return []
        
        return self.find_similar_drugs(drug_data['SMILES'], top_k)
    
    def batch_similarity(self, query_smiles: str, smiles_list: List[str]) -> List[float]:
        """
        Calculate similarity between query SMILES and a list of SMILES
        
        Args:
            query_smiles (str): Query SMILES string
            smiles_list (List[str]): List of SMILES strings
            
        Returns:
            List[float]: List of similarity scores
        """
        similarities = []
        
        for smiles in smiles_list:
            similarity = self.calculate_tanimoto_similarity(query_smiles, smiles)
            similarities.append(similarity)
        
        return similarities
    
    def get_similarity_matrix(self) -> np.ndarray:
        """
        Generate similarity matrix for all drugs in database
        
        Returns:
            np.ndarray: Similarity matrix
        """
        try:
            if len(self.fingerprints) == 0:
                return np.array([])
            
            # Calculate pairwise Jaccard similarities
            distances = pairwise_distances(self.fingerprints, metric='jaccard')
            similarities = 1 - distances
            
            return similarities
            
        except Exception as e:
            print(f"❌ Error generating similarity matrix: {e}")
            return np.array([])
    
    def get_statistics(self) -> Dict[str, Any]:
        """
        Get statistics about the similarity engine
        
        Returns:
            Dict: Statistics dictionary
        """
        stats = {
            "total_drugs": len(self.fingerprints),
            "fingerprint_size": 1024,
            "knn_configured": self.knn_model is not None,
            "rdkit_available": RDKIT_AVAILABLE
        }
        
        if len(self.fingerprints) > 0:
            # Calculate some basic statistics
            avg_bits_set = np.mean(np.sum(self.fingerprints, axis=1))
            stats["avg_bits_set"] = avg_bits_set
            stats["fingerprint_density"] = avg_bits_set / 1024
        
        return stats