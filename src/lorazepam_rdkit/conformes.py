from rdkit import Chem 
from rdkit.Chem import AllChem, rdMolAlign 

def prepare_3d_molecule(mol:Chem.Mol) -> Chem.Mol: 
    """Add hydrogens""" 
    return Chem.AddHs(mol) 

def generate_conformers(): 
    pass 
