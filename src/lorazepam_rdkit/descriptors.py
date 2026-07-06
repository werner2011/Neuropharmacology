from rdkit import Chem 
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors 
def calc_descriptors(mol: Chem.Mol) -> dict: 
    """Basic physicochemical descriptors""" 
    return{
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "molecular_weight": Descriptors.MolWt(mol),
        "exact_molecular_weight": Descriptors.ExactMolWt(mol),
        "logp_rdkit": Crippen.MolLogP(mol),
        "molar_refractivity": Crippen.MolMR(mol),
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "QED": QED.qed(mol),
    }

def Lipinski_rules(mol: Chem.Mol)->dict: 
    molecular_weight = Descriptors.MolWt(mol) 
    logp = Crippen.MolLogP(mol) 
    hbd = Lipinski.NumHDonors(mol) 
    hba = Lipinski.NumHAcceptors(mol) 

    rules = {
        "MW<=500": molecular_weight<=500, 
        "LogP": logp <=5, 
        "HBD": hbd <=5, 
        "HBA": hba <=10, 
    }
    return {
        "molecular_weight": molecular_weight,
        "logp": logp,
        "hbd": hbd,
        "hba": hba,
        "rules": rules,
        "violations": sum(not passed for passed in rules.values()),
    }

 
