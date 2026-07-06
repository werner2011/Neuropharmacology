import time 
from pathlib import Path 
import pandas as pd 
import requests 

COMPOUNDS = [
    "lorazepam",
    "diazepam",
    "oxazepam",
    "temazepam",
    "clonazepam",
    "alprazolam",
    "chlordiazepoxide",
    "nitrazepam",
    "flurazepam",
    "midazolam", #głupi jaś 
]
PROPERTIES = [
    "MolecularFormula",
    "MolecularWeight",
    "CanonicalSMILES",
    "IsomericSMILES",
    "XLogP",
    "TPSA",
    "HBondDonorCount",
    "HBondAcceptorCount",
    "RotatableBondCount",
]
def get_data(name: str) -> dict: 
    """Pobiera dane dla zwiazku z PubChem""" 
    properties_text = ",".join(PROPERTIES) 
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{name}/property/{properties_text}/JSON"
    )
    response = requests.get(url, timeout=30) 
    if response.status_code!=200: 
        raise ValueError(f"Nie udalo sie pobrac danych dla: {name}") 
    
    data = response.json() 
    compound_data = data["PropertyTable"]["Properties"][0]
    compound_data["name"] = name 
    return compound_data 

rows = [] 
for compound_name in COMPOUNDS: 
    try: 
        compound_data = get_data(compound_name) 
        rows.append(compound_data) 
        print(f"Pobrano: {compound_name}") 
        time.sleep(0.2) 
    except Exception as error: 
        print(f"Blad dla {compound_name}: {error}") 

df = pd.DataFrame(rows) 
df =df.rename(
    columns={
        "CID": "cid",
        "MolecularFormula": "formula",
        "MolecularWeight": "molecular_weight",
        "CanonicalSMILES": "canonical_smiles",
        "IsomericSMILES": "isomeric_smiles",
        "XLogP": "xlogp_pubchem",
        "TPSA": "tpsa_pubchem",
        "HBondDonorCount": "hbd_pubchem",
        "HBondAcceptorCount": "hba_pubchem",
        "RotatableBondCount": "rotatable_bonds_pubchem",
    }
)
df["source"] = "PubChem" 
output_path = Path("data/benzadiazepines.csv") 
output_path.parent.mkdir(parents=True, exist_ok=True) 
df.to_csv(output_path, index=False) 
print(f"Zapisano plik: {output_path}") 