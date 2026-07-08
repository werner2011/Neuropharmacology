from rdkit import Chem 
Patterny = { #SMARTS - opisanie wzorcow chemicznych 
   "benzene_ring": "c1ccccc1",
    "aryl_chloride": "c[Cl]",
    "carbonyl": "[CX3]=[OX1]",
    "amide_or_lactam": "C(=O)N",
    "imine": "C=N",
    "hydroxyl": "[OX2H]",
    "nitrogen": "[N]",
    "oxygen": "[O]",
    "chlorine": "[Cl]", 
}
def find_patterns(mol:Chem.Mol) -> dict: 
    results = {} 
    for name, smarts in Patterny.items(): 
        pattern = Chem.MolFromSmarts(smarts) 
        if pattern is None: 
            raise ValueError(f"Inwalid pattern {smarts}") 
        
        matches = mol.GetSubstructMatches(pattern) 
        results[name] = {
            "smarts": smarts, 
            "count": len(matches), 
            "matches": matches, 
        }
    
    return results  

def get_atoms_from_smarts(mol: Chem.Mol, smarts: str) -> list[int]: 
    pattern = Chem.MolFromSmarts(smarts) 
    matches = mol.GetSubstructMatches(pattern) 
    atom_indices = [] 
    for match in matches: 
        for atom_index in match: 
            if atom_index not in atom_indices: 
                atom_indices.append(atom_index) 

    atom_indices.sort() 
    return atom_indices 

def get_bonds_from_atoms(mol:Chem.Mol, atom_indices: list[int])-> list[int]: 
    bond_indices = [] 
    for bond in mol.GetBonds(): 
        first_atom = bond.GetBeginAtomIdx() 
        second_atom = bond.GetEndAtomIdx() 
        if first_atom in atom_indices and second_atom in atom_indices: 
            bond_indices.append(bond.GetIdx()) 

    return bond_indices 