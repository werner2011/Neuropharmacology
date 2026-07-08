from rdkit import Chem, DataStructs 
from rdkit.Chem import MACCSkeys
from rdkit.Chem import rdFingerprintGenerator 
def morgan_fingerprint(
        mol: Chem.Mol, 
        radius: int =2, 
        n_bits: int=2048 
): 
    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius, 
        fpSize=n_bits, 
    )
    fingerprint = generator.GetFingerprint(mol) 
    return fingerprint 

def MACCS_fingerprint(mol:Chem.Mol): 
    return MACCSkeys.GenMACCSKeys(mol) 

def Tanimoto_similarity(mol1: Chem.Mol, mol2: Chem.Mol) -> float: 
    fp1 = morgan_fingerprint(mol1) 
    fp2 = morgan_fingerprint(mol2) 
    similarity = DataStructs.TanimotoSimilarity(fp1, fp2) 
    return similarity 

def similarity_to_ref(reference_mol: Chem.Mol, molecules: list[Chem.Mol], names: list[str]) -> list[dict]: 
    results = [] 
    reference_fp = morgan_fingerprint(reference_mol) 
    for name, mol in zip(names, molecules): 
        fp = morgan_fingerprint(mol)
        similarity = DataStructs.TanimotoSimilarity(reference_fp, fp) 
        results.append(
            {
                "name": name, 
                "tanimoto_to_reference" : similarity, 
            }
        )
        results.sort(
            key=lambda row: row['tanimoto_to_reference'], 
            reverse=True
        )
        return results 
    
def fingerprint_on_bits(mol:Chem.Mol) -> list[int]: 
    fp = morgan_fingerprint(mol) 
    return list(fp.GetOnBits()) 