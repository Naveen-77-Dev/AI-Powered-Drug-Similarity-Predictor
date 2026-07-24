
"""
Data Handler for Drug Database
Manages CSV file operations and drug data retrieval
"""

import pandas as pd
import os
from typing import Optional, List, Dict, Any

class DrugDataHandler:
    def __init__(self, csv_path: str):
        """
        Initialize the drug data handler
        
        Args:
            csv_path (str): Path to the CSV file containing drug data
        """
        self.csv_path = csv_path
        self.df = None
        self.load_data()
    
    def load_data(self) -> None:
        """Load drug data from CSV file"""
        try:
            if not os.path.exists(self.csv_path):
                raise FileNotFoundError(f"CSV file not found: {self.csv_path}")
            
            self.df = pd.read_csv(self.csv_path)
            
            # Validate required columns
            required_columns = ['DrugName', 'SMILES', 'Composition', 'Usage', 'SideEffects', 'Alternatives']
            missing_columns = [col for col in required_columns if col not in self.df.columns]
            
            if missing_columns:
                raise ValueError(f"Missing required columns in CSV: {missing_columns}")
            
            # Clean data
            self.df = self.df.dropna(subset=['DrugName', 'SMILES'])
            self.df['DrugName'] = self.df['DrugName'].str.strip()
            self.df['SMILES'] = self.df['SMILES'].str.strip()
            
            print(f"✅ Loaded {len(self.df)} drugs from {self.csv_path}")
            
        except Exception as e:
            raise Exception(f"Error loading drug data: {e}")
    
    def find_drug_by_name(self, drug_name: str) -> Optional[Dict[str, Any]]:
        """
        Find a drug by its name (case-insensitive)
        
        Args:
            drug_name (str): Name of the drug to search for
            
        Returns:
            Optional[Dict]: Drug data as dictionary if found, None otherwise
        """
        if self.df is None:
            return None
        
        # Case-insensitive search
        mask = self.df['DrugName'].str.lower() == drug_name.lower()
        result = self.df[mask]
        
        if not result.empty:
            return result.iloc[0].to_dict()
        
        return None
    
    def find_drug_by_smiles(self, smiles: str) -> Optional[Dict[str, Any]]:
        """
        Find a drug by its SMILES string
        
        Args:
            smiles (str): SMILES string to search for
            
        Returns:
            Optional[Dict]: Drug data as dictionary if found, None otherwise
        """
        if self.df is None:
            return None
        
        mask = self.df['SMILES'] == smiles
        result = self.df[mask]
        
        if not result.empty:
            return result.iloc[0].to_dict()
        
        return None
    
    def get_all_drugs(self) -> pd.DataFrame:
        """
        Get all drugs in the database
        
        Returns:
            pd.DataFrame: DataFrame containing all drug data
        """
        return self.df.copy() if self.df is not None else pd.DataFrame()
    
    def get_all_drug_names(self) -> List[str]:
        """
        Get list of all drug names
        
        Returns:
            List[str]: List of drug names
        """
        if self.df is None:
            return []
        
        return sorted(self.df['DrugName'].tolist())
    
    def get_all_smiles(self) -> List[str]:
        """
        Get list of all SMILES strings
        
        Returns:
            List[str]: List of SMILES strings
        """
        if self.df is None:
            return []
        
        return self.df['SMILES'].tolist()
    
    def search_drugs(self, query: str) -> List[Dict[str, Any]]:
        """
        Search drugs by name (partial match, case-insensitive)
        
        Args:
            query (str): Search query
            
        Returns:
            List[Dict]: List of matching drugs
        """
        if self.df is None:
            return []
        
        # Partial match search
        mask = self.df['DrugName'].str.lower().str.contains(query.lower(), na=False)
        results = self.df[mask]
        
        return [row.to_dict() for _, row in results.iterrows()]
    
    def get_drug_count(self) -> int:
        """
        Get total number of drugs in database
        
        Returns:
            int: Number of drugs
        """
        return len(self.df) if self.df is not None else 0
    
    def validate_data(self) -> Dict[str, Any]:
        """
        Validate the loaded data and return statistics
        
        Returns:
            Dict: Validation statistics
        """
        if self.df is None:
            return {"status": "error", "message": "No data loaded"}
        
        stats = {
            "status": "success",
            "total_drugs": len(self.df),
            "unique_drugs": self.df['DrugName'].nunique(),
            "unique_smiles": self.df['SMILES'].nunique(),
            "missing_data": {
                "DrugName": self.df['DrugName'].isnull().sum(),
                "SMILES": self.df['SMILES'].isnull().sum(),
                "Composition": self.df['Composition'].isnull().sum(),
                "Usage": self.df['Usage'].isnull().sum(),
                "SideEffects": self.df['SideEffects'].isnull().sum(),
                "Alternatives": self.df['Alternatives'].isnull().sum()
            }
        }
        
        return stats
    
    def add_drug(self, drug_data: Dict[str, Any]) -> bool:
        """
        Add a new drug to the database (in memory only)
        
        Args:
            drug_data (Dict): Drug information
            
        Returns:
            bool: True if successful, False otherwise
        """
        try:
            if self.df is None:
                return False
            
            # Validate required fields
            required_fields = ['DrugName', 'SMILES', 'Composition', 'Usage', 'SideEffects', 'Alternatives']
            if not all(field in drug_data for field in required_fields):
                return False
            
            # Check if drug already exists
            if self.find_drug_by_name(drug_data['DrugName']) is not None:
                return False
            
            # Add new row
            new_row = pd.DataFrame([drug_data])
            self.df = pd.concat([self.df, new_row], ignore_index=True)
            
            return True
            
        except Exception:
            return False