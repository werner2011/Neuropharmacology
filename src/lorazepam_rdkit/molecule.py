from pathlib import Path 
from rdkit import Chem 
def mol_smiles(smiles: str)-> Chem.Mol: 
    """Convert SMILES into an RDKit Mol object""" 
    mol = Chem.MolFromSmiles(smiles) 
    if mol is None: 
        raise ValueError(f"Invalid SMILES: {smiles}") 
    
    return mol 

def read_smi(path: str | Path) -> tuple[str, str, Chem.Mol]: 
    """Read a simple .smi file""" 
    path = Path(path) 
    line = path.read_text(encoding="utf-08").strip() 
    if not line: 
        raise ValueError(f"Empty .smi file {path}") 
    
    parts = line.split(maxsplit=1) 
    smiles = parts[0] 
    name = parts[1] if len(parts) >1 else "unknown" 
    mol = mol_smiles(smiles) 
    return name, smiles, mol 

def canonical_smiles(mol:Chem.Mol, isomeric: bool=True) -> str: 
    """Return canonical RDKit SMILES""" 
    return Chem.MolToSmiles(mol, isomericSmiles=isomeric) 

def molecule_summary(mol:Chem.Mol) -> dict: 
    return {
        "num_atoms": mol.GetNumAtoms(), 
        "num_heavy_atoms": mol.GetNumHeavyAtoms(), 
        "num_bonds": mol.GetNumBonds(), 
        "num_rings": mol.GetRingInfo().NumRings(), 
        "canonical_smiles": canonical_smiles(mol)
    }
  