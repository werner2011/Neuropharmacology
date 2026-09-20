import pandas as pd 
import numpy as np 
from pathlib import Path
import matplotlib.pyplot as plt 
from rdkit import Chem, DataStructs, ML
from rdkit.Chem import AllChem, Descriptors, Draw, Crippen, Lipinski, QED, rdMolDescriptors , rdFingerprintGenerator
from rdkit.ML.Cluster import Butina 
from rdkit.Chem.Scaffolds import MurckoScaffold 
PROJECT_DIR = Path(__file__).resolve().parent.parent 
DATA_FILE = PROJECT_DIR / 'data' / 'benzadiazepines.csv' 

def load_benzadiazepines(csv_file: Path): 
    df = pd.read_csv(csv_file) 
    df['mol'] = df['SMILES'].apply(Chem.MolFromSmiles)  
    invalid = df['mol'] 
    if invalid.any(): 
        print('Niepoprawny SMILES')
        print(df.loc[invalid, ['name', 'SMILES']]) 

    df = df.loc[~invalid].copy() 
    df['canonical_smiles'] = df['mol'].apply(lambda mol: Chem.MolToSmiles(mol, canonical=True)) 

    return df 

def descriptors(mol:Chem.Mol) -> dict: 
    """Obliczenie deskryptorów 2D""" 
    return {
        "MW_RDKit": Descriptors.MolWt(mol),
        "ExactMW": Descriptors.ExactMolWt(mol),

        "LogP_RDKit": Crippen.MolLogP(mol),
        "TPSA_RDKit": rdMolDescriptors.CalcTPSA(mol),

        "HBD_RDKit": Lipinski.NumHDonors(mol),
        "HBA_RDKit": Lipinski.NumHAcceptors(mol),

        "RotatableBonds_RDKit": Lipinski.NumRotatableBonds(mol),

        "HeavyAtoms": mol.GetNumHeavyAtoms(),
        "Heteroatoms": rdMolDescriptors.CalcNumHeteroatoms(mol),

        "Rings": rdMolDescriptors.CalcNumRings(mol),
        "AromaticRings": rdMolDescriptors.CalcNumAromaticRings(mol),

        "FractionCSP3": rdMolDescriptors.CalcFractionCSP3(mol),

        "QED": QED.qed(mol),
    }

# Morgan fingerprint parameters
MORGAN_RADIUS = 2
MORGAN_BITS = 2048
def calculate_fingerprints(molecules, radius=MORGAN_RADIUS, fp_size=MORGAN_BITS): 
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=fp_size) 

    fingerprints = [
        generator.GetFingerprint(mol) for mol in molecules 
    ]
    return fingerprints 

def Tanimoto_matrix(fingerprints): 
    """
    Obliczenie macierzy podobieństwa Tanimoto 
    """ 
    n = len(fingerprints) 
    matrix = np.zeros((n,n)) 

    for i in range(n): 
        similarities = DataStructs.BulkTanimotoSimilarity(fingerprints[i], fingerprints) 
        matrix[i, :] = similarities 

    return matrix 

