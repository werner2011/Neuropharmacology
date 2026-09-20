import pandas as pd 
import numpy as np 
from pathlib import Path
import matplotlib.pyplot as plt 
from rdkit import Chem, DataStructs, ML
from rdkit.Chem import AllChem, Descriptors, Draw, Crippen, Lipinski, QED, rdMolDescriptors , rdFingerprintGenerator
from rdkit.ML.Cluster import Butina 
from rdkit.Chem.Scaffolds import MurckoScaffold 
PROJECT_DIR = Path(__file__).resolve().parent.parent 
FIGURES_DIR = PROJECT_DIR / 'results' / 'figures'
RESULTS_DIR = PROJECT_DIR / 'results'
DATA_FILE = PROJECT_DIR / 'data' / 'benzadiazepines.csv' 

def load_benzadiazepines(csv_file: Path): 
    df = pd.read_csv(csv_file) 
    df['mol'] = df['SMILES'].apply(Chem.MolFromSmiles)  
    invalid = df['mol'].isna() 
    if invalid.any(): 
        print('Niepoprawny SMILES')
        print(df.loc[invalid, ['name', 'SMILES']]) 

    df = df.loc[~invalid].copy() 
    df['canonical_smiles'] = df['mol'].apply(lambda mol: Chem.MolToSmiles(mol, canonical=True)) 

    return df 

def calculate_descriptors(mol:Chem.Mol) -> dict: 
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

BUTINA_CUTOFF = 0.40 
def cluster_molecules(fingerprints, cutoff=BUTINA_CUTOFF): 
    """
    Grupuje cząsteczki używając klastrowania Butiny 
    """
    n = len(fingerprints) 
    distances = [] 

    for i in range(1,n): 
        similarities = DataStructs.BulkTanimotoSimilarity(fingerprints[i], fingerprints[:i]) 
        distances.extend(1.0 - similarity for similarity in similarities) 

    clusters = Butina.ClusterData(distances, nPts=n, distThresh=cutoff, isDistData=True) 
    cluster_ids = np.zeros(n, dtype=int) 

    for cluster_id, cluster in enumerate(clusters, start=1):
        for molecule_index in cluster: 
            cluster_ids[molecule_index] = cluster_id 

    return cluster_ids, clusters 

def get_scaffold(mol: Chem.Mol) -> str:
    """
    Returns the Bemis-Murcko scaffold as SMILES.
    """
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    return Chem.MolToSmiles(scaffold)

def plot_molecule_grid(df: pd.DataFrame):
    """
    Creates a grid showing all analysed molecules.
    """
    image = Draw.MolsToGridImage(
        df["mol"].tolist(),
        legends=df["name"].tolist(),
        molsPerRow=4,
        subImgSize=(300, 250),
    )
    output_file = FIGURES_DIR / "molecule_grid.png"
    image.save(output_file)
    print(f"Saved: {output_file}")


def plot_similarity_matrix(similarity_matrix, names,):
    """
    Creates heatmap of Tanimoto similarity.
    """
    fig, ax = plt.subplots(figsize=(9, 8))
    image = ax.imshow(
        similarity_matrix,
        vmin=0,
        vmax=1,
    )

    ax.set_xticks(range(len(names)))
    ax.set_yticks(range(len(names)))

    ax.set_xticklabels(
        names,
        rotation=90,
    )

    ax.set_yticklabels(names)
    ax.set_title("Morgan fingerprint similarity")

    colorbar = fig.colorbar(image,ax=ax,)

    colorbar.set_label("Tanimoto similarity" )

    plt.tight_layout()
    output_file = (FIGURES_DIR/ "tanimoto_similarity.png")

    plt.savefig(output_file,dpi=300,bbox_inches="tight",)
    plt.close()
    print(f"Saved: {output_file}")


def plot_logp_tpsa(df: pd.DataFrame):
    """
    Simple physicochemical chemical-space plot.
    """
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(df["LogP_RDKit"],df["TPSA_RDKit"],)

    for _, row in df.iterrows():
        ax.annotate(
            row["name"],
            (
                row["LogP_RDKit"],
                row["TPSA_RDKit"],
            ),
            xytext=(5, 5),
            textcoords="offset points",
        )

    ax.set_xlabel("LogP")
    ax.set_ylabel("TPSA [Å²]")

    ax.set_title("Physicochemical space of benzodiazepines")
    plt.tight_layout()
    output_file = ( FIGURES_DIR/ "logp_vs_tpsa.png")
    plt.savefig(output_file,dpi=300,bbox_inches="tight",)
    plt.close()
    print(f"Saved: {output_file}")

def main(): 
    df = load_benzadiazepines(DATA_FILE)
    descriptor_records = [calculate_descriptors(mol) for mol in df["mol"]]
    descriptor_df = pd.DataFrame(descriptor_records)
    df = pd.concat(
        [
            df.reset_index(drop=True),
            descriptor_df,
        ],
        axis=1,
    )
    fingerprints = calculate_fingerprints(df["mol"])
    similarity_matrix = Tanimoto_matrix(fingerprints)

    names = df["name"].tolist()
    similarity_df = pd.DataFrame(similarity_matrix,index=names,columns=names,)

    cluster_ids, clusters = cluster_molecules(fingerprints)
    df["cluster"] = cluster_ids

    df["murcko_scaffold"] = df["mol"].apply(get_scaffold)

    output_columns = [
        "cid",
        "name",
        "formula",
        "SMILES",
        "canonical_smiles",
        "MW_RDKit",
        "ExactMW",
        "LogP_RDKit",
        "TPSA_RDKit",
        "HBD_RDKit",
        "HBA_RDKit",
        "RotatableBonds_RDKit",
        "HeavyAtoms",
        "Heteroatoms",
        "Rings",
        "AromaticRings",
        "FractionCSP3",
        "QED",
        "cluster",
        "murcko_scaffold",
    ]

    results_file = (RESULTS_DIR/ "benzodiazepines_2d_analysis.csv")
    df[output_columns].to_csv(results_file,index=False,)

    similarity_file = (RESULTS_DIR/ "tanimoto_similarity.csv")

    similarity_df.to_csv(similarity_file)

    plot_molecule_grid(df)
    plot_similarity_matrix(similarity_matrix, names) 
    plot_logp_tpsa(df)

    print("\nClusters:")

    for cluster_id, cluster in enumerate(
        clusters,
        start=1,
    ):

        cluster_names = [
            names[index]
            for index in cluster
        ]

        print(
            f"Cluster {cluster_id}: "
            f"{', '.join(cluster_names)}"
        )

    print("\nResults saved:")
    print(results_file)
    print(similarity_file)

    print("\nAnalysis finished.")


if __name__ == "__main__":
    main()
