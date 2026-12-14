import re
from pathlib import Path

import gemmi
from pandda_gemmi import constants
from pandda_gemmi.dataset.small import get_fragment_mol_from_dataset_cif_path


def check_pdb_file(path):
    try:
        st = gemmi.read_structure(str(path))
        num_atoms = 0
        for model in st:
            for chain in model:
                for residue in chain:
                    for atom in residue:
                        num_atoms += 1

        if num_atoms > 1:
            return True
    except Exception as e:
        print(e)
        return False

def check_pdb_ligand_file(path):
    try:
        st = gemmi.read_structure(str(path))
        num_atoms = 0
        for model in st:
            for chain in model:
                for residue in chain:
                    if residue.name in constants.RESIDUE_NAMES:
                        return False
                    for atom in residue:
                        num_atoms += 1

        if num_atoms > 1:
            return True
    except Exception as e:
        print(e)
        return False

def check_mtz_file(path):
    try:
        mtz = gemmi.read_mtz_file(str(path))
        return True
    except Exception as e:
        print(e)
        return False




def check_cif_file(path, max_ligand_atoms=100):
    try:
        # cif = gemmi.cif.read_file(str(path))
        mol = get_fragment_mol_from_dataset_cif_path(path)

        if mol.GetNumAtoms() > max_ligand_atoms:
            return Exception(
                f'Molecule at {path} has more atoms than PanDDA is configured to accept. This may break parts of the program. If you are really screening such a large ligand add the option "--max_ligand_atoms={mol.GetNumAtoms()+1}", otherwise consider removing this ligand from the input data"'
                )
        return True
    except Exception as e:
        # print(f"FAILED TO LOAD CIF AT {path}. Error is:\n {e}")
        return Exception(f"FAILED TO LOAD CIF AT {path}. Error is:\n {e}")


def check_smiles_file(path):
    try:
        with open(path, 'r') as f:
            smiles = f.read()
        if len(smiles) > 1:
            return True
    except Exception as e:
        print(e)
        return False


def get_input_pdb_file(path, pdb_regex, check_input=True):
    input_pdb_files = [pdb_path for pdb_path in path.glob(pdb_regex)]
    if len(input_pdb_files) == 0:
        input_pdb_file = None
        print(f"NO PDBS IN DIR: {path} WITH REGEX: {pdb_regex}")
    else:
        input_pdb_file: Path = input_pdb_files[0]
        if check_input:
            if not check_pdb_file(input_pdb_file):
                print(f"CHECK FAILURE: {input_pdb_file}")
                input_pdb_file = None
    return input_pdb_file


def get_input_mtz_file(path, mtz_regex, check_input=True):
    input_mtz_files = [mtz_path for mtz_path in path.glob(mtz_regex)]
    if len(input_mtz_files) == 0:
        input_mtz_file = None
        print(f"NO MTZS IN DIR: {path} WITH REGEX: {mtz_regex}")

    else:
        input_mtz_file: Path = input_mtz_files[0]
        if check_input:
            if not check_mtz_file(input_mtz_file):
                print(f"CHECK FAILURE: {input_mtz_file}")
                input_mtz_file = None
    return input_mtz_file


class LigandFiles:
    def __init__(self, ligand_cif, ligand_smiles, ligand_pdb):
        self.ligand_cif = ligand_cif
        self.ligand_smiles = ligand_smiles
        self.ligand_pdb = ligand_pdb


def parse_dir_ligands(path: Path, ligand_cif_regex, ligand_smiles_regex, ligand_pdb_regex, check_input, max_ligand_atoms=100):
    ligand_keys = {}
    exceptions = []
    for file_path in path.glob("*"):
        name = file_path.name
        stem = file_path.stem

        # Ignore some common names
        skip = False
        for pattern in constants.LIGAND_IGNORE_REGEXES:
            if re.match(
                    str(pattern),
                    str(name),
            ):
                skip = True
                print(f'Ligand name: {name} matches a ligand ignore regex! Skipping!')
        if skip:
            continue

        if re.match(ligand_cif_regex, name):
            checked = True
            if check_input:
                checked = check_cif_file(file_path, max_ligand_atoms=max_ligand_atoms)
            if checked & (type(checked) is not Exception):
                if stem in ligand_keys:
                    ligand_keys[stem].ligand_cif = file_path
                else:
                    ligand_keys[stem] = LigandFiles(file_path, None, None)
            elif type(checked) == Exception:
                exceptions.append(checked)
            else:
                exceptions.append(checked)
                print(f'Ligand name: {name} fails cif check!')

        elif re.match(ligand_smiles_regex, name):
            checked = True
            if check_input:
                checked = check_smiles_file(file_path)
            if checked:
                if stem in ligand_keys:
                    ligand_keys[stem].ligand_smiles = file_path
                else:
                    ligand_keys[stem] = LigandFiles(None, file_path, None)
            else:
                print(f'Ligand name: {name} fails smiles check!')

        elif re.match(ligand_pdb_regex, name):
            checked = True
            if check_input:
                checked = check_pdb_ligand_file(file_path)
            if checked:
                if stem in ligand_keys:
                    ligand_keys[stem].ligand_pdb = file_path
                else:
                    ligand_keys[stem] = LigandFiles(None, None, file_path)
            else:
                print(f'Ligand name: {name} fails pdb check!')

        else:
            print(f'Ligand name: {name} matches no known ligand file type!')
            continue

    return ligand_keys, exceptions


def get_input_ligands(
        path: Path, 
        ligand_dir_regex, 
        ligand_cif_regex, 
        ligand_smiles_regex, 
        ligand_pdb_regex, 
        check_input=True,
        max_ligand_atoms=100,
        ):
    path_ligands = {}
    exceptions = []

    # First, look for ligand files directly in the dataset directory (a "flat"
    # layout, e.g. ligand.cif / ligand.pdb beside the pdb/mtz). This is the
    # layout used by the published PanDDA benchmark datasets on Zenodo, and
    # without this a flat dataset is filtered out with "no ligand data!" unless
    # the ligands are manually moved into a subdirectory.
    ligand_data, _exceptions = parse_dir_ligands(
            path,
            ligand_cif_regex,
            ligand_smiles_regex,
            ligand_pdb_regex,
            check_input,
            max_ligand_atoms=max_ligand_atoms,
    )
    exceptions += _exceptions
    for ligand_key, ligand_files in ligand_data.items():
        if ligand_files.ligand_cif:
            path_ligands[ligand_key] = ligand_files

    # Then look inside any subdirectory matching ligand_dir_regex (e.g.
    # "compound"). Subdirectory ligands take precedence when more complete.
    for ligand_dir_path in path.glob("*"):
        # Only directories can be ligand subdirectories; skip the flat files
        # already handled above.
        if not ligand_dir_path.is_dir():
            continue
        match = re.match(str(ligand_dir_regex), str(ligand_dir_path.name))
        if match:
            ligand_dir_ligands, _exceptions = parse_dir_ligands(
                ligand_dir_path,
                ligand_cif_regex,
                ligand_smiles_regex,
                ligand_pdb_regex,
                check_input,
                max_ligand_atoms=max_ligand_atoms
            )
            exceptions += _exceptions
            for ligand_key, ligand_files in ligand_dir_ligands.items():
                # Only update if more complete
                if ligand_key in path_ligands:
                    if ligand_files.ligand_cif:
                        if ligand_files.ligand_pdb:
                            path_ligands[ligand_key] = ligand_files

                # Or entirely new
                else:
                    if ligand_files.ligand_cif:
                        path_ligands[ligand_key] = ligand_files

    return path_ligands, exceptions


class DatasetDir:
    def __init__(
            self,
            path: Path,
            output_dir: Path,
            pdb_regex: str = constants.ARGS_PDB_REGEX_DEFAULT,
            mtz_regex: str = constants.ARGS_MTZ_REGEX_DEFAULT,
            ligand_dir_regex: str = constants.ARGS_LIGAND_DIR_REGEX_DEFAULT,
            ligand_cif_regex: str = constants.ARGS_LIGAND_CIF_REGEX_DEFAULT,
            ligand_smiles_regex: str = constants.ARGS_LIGAND_SMILES_REGEX_DEFAULT,
            ligand_pdb_regex: str = constants.ARGS_LIGAND_PDB_REGEX_DEFAULT,
    ):
        # Get the dtag
        self.dtag = path.name
        
        # Get pdb
        self.input_pdb_file = get_input_pdb_file(path, pdb_regex)

        # Get mtz
        self.input_mtz_file = get_input_mtz_file(path, mtz_regex)

        # Get the ligands
        self.input_ligands, exceptions = get_input_ligands(
            path,
            ligand_dir_regex,
            ligand_cif_regex,
            ligand_smiles_regex,
            ligand_pdb_regex,
        )
        self.input_ligand_exceptions = exceptions

        self.path = path


class PanDDAInput:
    def __init__(
            self,
            input_dir: Path,
            output_dir: Path,
            pdb_regex: str = constants.ARGS_PDB_REGEX_DEFAULT,
            mtz_regex: str = constants.ARGS_MTZ_REGEX_DEFAULT,
            ligand_dir_regex: str = constants.ARGS_LIGAND_DIR_REGEX_DEFAULT,
            ligand_cif_regex: str = constants.ARGS_LIGAND_CIF_REGEX_DEFAULT,
            ligand_smiles_regex: str = constants.ARGS_LIGAND_SMILES_REGEX_DEFAULT,
            ligand_pdb_regex: str = constants.ARGS_LIGAND_PDB_REGEX_DEFAULT,
    ):
        self.input_dir = input_dir
        self.dataset_dirs = {
            dataset_dir.dtag: dataset_dir
            for dataset_dir
            in [
                DatasetDir(
                    path,
                    output_dir,
                    pdb_regex,
                    mtz_regex,
                    ligand_dir_regex,
                    ligand_cif_regex,
                    ligand_smiles_regex,
                    ligand_pdb_regex,
                )
                for path in input_dir.glob("*")
            ]
            if (dataset_dir.input_pdb_file and dataset_dir.input_mtz_file)
        }

        for dataset_dir in self.dataset_dirs:
            if len(dataset_dir.exceptions) >0:
                print(f'Exceptions in loading ligand data:')
                for exception in dataset_dir.exceptions:
                    print(exception.args)
                raise Exception(f'Malformed input data! Correct the issues with the ligand data identified above to proceed!')

    def apply(self):
        ...

    def load_datasets(self):
        ...
