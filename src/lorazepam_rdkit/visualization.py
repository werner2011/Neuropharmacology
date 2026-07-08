from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw
from lorazepam_rdkit.substructures import get_atoms_from_smarts, get_bonds_from_atoms

def draw_molecule(
    mol: Chem.Mol,
    output_path: str | Path,
    legend: str = "",
    size: tuple[int, int] = (500, 400),
) -> None:
    """Draw one molecule to PNG file."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    Draw.MolToFile(
        mol,
        str(output_path),
        legend=legend,
        size=size,
    )

def draw_molecules_grid(
    molecules: list[Chem.Mol],
    names: list[str],
    output_path: str | Path,
    mols_per_row: int = 4,
) -> None:
    """Draw many molecules in one grid image."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    image = Draw.MolsToGridImage(
        molecules,
        legends=names,
        molsPerRow=mols_per_row,
        subImgSize=(300, 250),
    )
    image.save(output_path)

def draw_substructure(
    mol: Chem.Mol,
    smarts: str,
    output_path: str | Path,
    legend: str = "",
) -> None:
    """Draw molecule with selected SMARTS pattern highlighted."""
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    atom_indices = get_atoms_from_smarts(mol, smarts)
    bond_indices = get_bonds_from_atoms(mol, atom_indices)

    image = Draw.MolToImage(
        mol,
        size=(500, 400),
        legend=legend,
        highlightAtoms=atom_indices,
        highlightBonds=bond_indices,
    )
    image.save(output_path)