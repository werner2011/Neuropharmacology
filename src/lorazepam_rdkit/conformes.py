from pathlib import Path 
from rdkit import Chem 
from rdkit.Chem import AllChem, rdMolAlign 

def prepare_3d_molecule(mol:Chem.Mol) -> Chem.Mol: 
    """Add hydrogens""" 
    return Chem.AddHs(mol) 

def generate_conformers(
    mol: Chem.Mol, 
    num_confs: int =20, 
    random_seed: int = 42, 
) -> tuple[Chem.Mol, list[int]]: 
    mol_3D = prepare_3d_molecule(mol) 
    params = AllChem.ETKDGv3() 
    params.randomSeed = random_seed
    params.numThreads = 0

    conf_ids = list(
        AllChem.EmbedMultipleConfs(
            mol_3D,
            numConfs=num_confs,
            params=params,
        )
    )

    if len(conf_ids) == 0:
        raise ValueError("No conformers generated.")

    return mol_3D, conf_ids
def optimize_conformers(
    mol_3d: Chem.Mol,
    conf_ids: list[int],
) -> list[dict]:
    """Optimize conformers with MMFF94s force field."""
    results = []

    properties = AllChem.MMFFGetMoleculeProperties(
        mol_3d,
        mmffVariant="MMFF94s",
    )

    if properties is None:
        raise ValueError("MMFF parameters are not available for this molecule.")

    for conf_id in conf_ids:
        status = AllChem.MMFFOptimizeMolecule(
            mol_3d,
            mmffVariant="MMFF94s",
            confId=conf_id,
            maxIters=500,
        )

        force_field = AllChem.MMFFGetMoleculeForceField(
            mol_3d,
            properties,
            confId=conf_id,
        )

        energy = force_field.CalcEnergy()

        results.append(
            {
                "conf_id": conf_id,
                "energy": energy,
                "status": status,
            }
        )

    results.sort(key=lambda row: row["energy"])

    return results


def get_best_conformer(
    mol: Chem.Mol,
    num_confs: int = 20,
) -> tuple[Chem.Mol, int, list[dict]]:
    """Generate conformers, optimize them and return the lowest-energy conformer."""
    mol_3d, conf_ids = generate_conformers(
        mol,
        num_confs=num_confs,
    )

    energy_results = optimize_conformers(
        mol_3d,
        conf_ids,
    )

    best_conf_id = energy_results[0]["conf_id"]

    return mol_3d, best_conf_id, energy_results


def save_best_conformer_sdf(
    mol_3d: Chem.Mol,
    conf_id: int,
    output_path: str | Path,
    molecule_name: str = "molecule",
) -> None:
    """Save selected conformer to SDF file."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    mol_3d.SetProp("_Name", molecule_name)

    writer = Chem.SDWriter(str(output_path))
    writer.write(mol_3d, confId=conf_id)
    writer.close()


def save_all_conformers_sdf(
    mol_3d: Chem.Mol,
    conf_ids: list[int],
    output_path: str | Path,
    molecule_name: str = "molecule",
) -> None:
    """Save all generated conformers to one SDF file."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    writer = Chem.SDWriter(str(output_path))

    for conf_id in conf_ids:
        mol_3d.SetProp("_Name", f"{molecule_name}_conf_{conf_id}")
        writer.write(mol_3d, confId=conf_id)

    writer.close()