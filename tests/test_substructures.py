from rdkit import Chem 
from lorazepam_rdkit.substructures import(
    find_patterns, 
    get_atoms_from_smarts, 
    get_bonds
)
smiles = "O=C1Nc2ccc(Cl)cc2C(c2ccccc2Cl)=NC1O" 
mol = Chem.MolFromSmiles(smiles) 
results = find_patterns(mol) 
print("Wzorce - liczebnosc") 
for name, data in results.items(): 
    print(name, ":", data["count"]) 

print("\nChlory dolaczone do C") 
atoms = get_atoms_from_smarts(mol, "c[Cl]") 
print(atoms) 
print("\nBonds between atoms") 
bonds = get_bonds(mol, atoms) 
print(bonds) 