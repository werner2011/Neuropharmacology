from pathlib import Path

import pandas as pd
from rdkit import Chem

from lorazepam_rdkit.molecule import (
    read_smi,
    mol_smiles,
    molecule_summary,
)

from lorazepam_rdkit.descriptors import (
    calc_descriptors,
    Lipinski_rules,
)

from lorazepam_rdkit.substructures import (
    find_patterns,
)

from lorazepam_rdkit.fingerprints import (
    similarity_to_ref,
)

from lorazepam_rdkit.conformes import (
    get_best_conformer,
    save_best_conformer_sdf,
)

from lorazepam_rdkit.visualization import (
    draw_molecule,
    draw_molecules_grid,
    draw_substructure,
)


DATA_DIR = Path("data")
RESULTS_DIR = Path("results")


def get_smiles_column(df: pd.DataFrame) -> str:
    """Find SMILES column in dataframe."""
    possible_columns = [
        "canonical_smiles",
        "isomeric_smiles",
        "SMILES",
        "ConnectivitySMILES",
    ]

    for column in possible_columns:
        if column in df.columns:
            return column

    raise ValueError("No SMILES column found in CSV file.")


def load_dataset(path: str | Path) -> tuple[list[str], list[Chem.Mol]]:
    """Load molecules from CSV file."""
    path = Path(path)

    df = pd.read_csv(path)

    smiles_column = get_smiles_column(df)

    names = []
    molecules = []

    for _, row in df.iterrows():
        name = row["name"]
        smiles = row[smiles_column]

        try:
            mol = mol_smiles(smiles)
            names.append(name)
            molecules.append(mol)

        except Exception as error:
            print(f"Problem with {name}: {error}")

    return names, molecules


def analyze_single_lorazepam() -> Chem.Mol:
    """Analyze lorazepam from .smi file."""
    name, smiles, mol = read_smi(DATA_DIR / "lorazepam.smi")

    print("=== LORAZEPAM ===")
    print("Name:", name)
    print("SMILES:", smiles)

    summary = molecule_summary(mol)
    descriptors = calc_descriptors(mol)
    lipinski = Lipinski_rules(mol)
    substructures = find_patterns(mol)

    print("\nMolecule summary:")
    print(summary)

    print("\nDescriptors:")
    print(descriptors)

    print("\nLipinski:")
    print(lipinski)

    print("\nSubstructures:")
    print(substructures)

    RESULTS_DIR.mkdir(exist_ok=True)

    pd.DataFrame([summary]).to_csv(
        RESULTS_DIR / "lorazepam_summary.csv",
        index=False,
    )

    pd.DataFrame([descriptors]).to_csv(
        RESULTS_DIR / "lorazepam_descriptors.csv",
        index=False,
    )

    pd.DataFrame([lipinski]).to_csv(
        RESULTS_DIR / "lorazepam_lipinski.csv",
        index=False,
    )

    pd.DataFrame([substructures]).to_csv(
        RESULTS_DIR / "lorazepam_substructures.csv",
        index=False,
    )

    draw_molecule(
        mol,
        RESULTS_DIR / "lorazepam.png",
        legend="lorazepam",
    )

    draw_substructure(
        mol,
        smarts="c1ccccc1",
        output_path=RESULTS_DIR / "lorazepam_benzene_ring.png",
        legend="benzene ring",
    )

    mol_3d, best_conf_id, energy_results = get_best_conformer(
        mol,
        num_confs=20,
    )

    pd.DataFrame(energy_results).to_csv(
        RESULTS_DIR / "lorazepam_conformer_energies.csv",
        index=False,
    )

    save_best_conformer_sdf(
        mol_3d,
        best_conf_id,
        RESULTS_DIR / "lorazepam_best_conformer.sdf",
        molecule_name="lorazepam",
    )

    print("\nBest conformer ID:", best_conf_id)
    print("Lowest energy:", energy_results[0]["energy"])

    return mol


def analyze_benzodiazepine_dataset(reference_mol: Chem.Mol) -> None:
    """Analyze benzodiazepine dataset from CSV."""
    names, molecules = load_dataset(DATA_DIR / "benzadiazepines.csv")

    descriptor_rows = []
    lipinski_rows = []
    substructure_rows = []

    for name, mol in zip(names, molecules):
        descriptors = calc_descriptors(mol)
        descriptors["name"] = name
        descriptor_rows.append(descriptors)

        lipinski = Lipinski_rules(mol)
        lipinski["name"] = name
        lipinski_rows.append(lipinski)

        substructures = find_patterns(mol)
        substructures["name"] = name
        substructure_rows.append(substructures)

    pd.DataFrame(descriptor_rows).to_csv(
        RESULTS_DIR / "benzodiazepines_descriptors.csv",
        index=False,
    )

    pd.DataFrame(lipinski_rows).to_csv(
        RESULTS_DIR / "benzodiazepines_lipinski.csv",
        index=False,
    )

    pd.DataFrame(substructure_rows).to_csv(
        RESULTS_DIR / "benzodiazepines_substructures.csv",
        index=False,
    )

    similarity_results = similarity_to_ref(
        reference_mol=reference_mol,
        molecules=molecules,
        names=names,
    )

    pd.DataFrame(similarity_results).to_csv(
        RESULTS_DIR / "similarity_to_lorazepam.csv",
        index=False,
    )

    draw_molecules_grid(
        molecules,
        names,
        RESULTS_DIR / "benzodiazepines_grid.png",
    )

    print("\n=== Similarity to lorazepam ===")
    for row in similarity_results:
        print(row["name"], row["tanimoto_to_reference"])


def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True)

    reference_mol = analyze_single_lorazepam()

    analyze_benzodiazepine_dataset(reference_mol)

    print("\nAnalysis finished.")
    print(f"Results saved in: {RESULTS_DIR}")


if __name__ == "__main__":
    main()