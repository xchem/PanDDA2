from pathlib import Path
import pandas as pd
import gemmi
from rdkit import Chem
import itertools
from rich import print as rprint

from pandda_gemmi.fs import PanDDAOutput
from pandda_gemmi import constants
from pandda_gemmi.dataset.structure import is_protein_residue
import numpy as np

def chain_to_seq(chain):
    seq = []
    insertion = []
    for res in chain:
        if is_protein_residue(res):
            seq.append(gemmi.one_letter_code([res.name]))
            insertion.append(str(res.seqid.num))

    return seq, insertion

def chain_is_protein(chain):
    if any([is_protein_residue(res) for res in chain]):
        return True
    else:
        return False

def get_insertion_mapping(ref_seq, ref_insertions, sequence, insertions):
    # Get the alignment
    alignment = gemmi.align_string_sequences(
        ref_seq,
        sequence,
        [],
        gemmi.AlignmentScoring('b'),
    )

    # Get the gap strings
    formatted_match = alignment.formatted(
        ''.join(ref_seq),
        ''.join(sequence),
    )
    aligned_ref, match_string, aligned_mov = formatted_match.splitlines()

    # Get native index to aligned index for the ref seq
    count = 0
    ref_to_aligned = {}
    for j, item in enumerate(aligned_ref):
        if item not in ['-', ' ']:
            ref_to_aligned[count] = j
            count += 1

    # Get the aligned index to native index for the mov seq
    mov_seq_index_to_key = {_j: _key for _j, _key in enumerate(insertions)}
    aligned_to_mov = {}
    count = 0
    for aligned_index, item in enumerate(aligned_mov):
        if item not in ['-', ' ']:
            aligned_to_mov[aligned_index] = mov_seq_index_to_key[count]
            count += 1

    # Generate the residue mapping
    residue_mapping = {}

    for ref_seqid_index, ref_seqid in enumerate(ref_insertions):
        # Get the alignment space index
        alignment_index = ref_to_aligned[ref_seqid_index]

        # Get the corresponding mov res at that alignment index
        mov_seq_res = aligned_mov[alignment_index]

        # Only consider matched residues
        if mov_seq_res != '-':
            # Get the mov seq index
            mov_seqid = aligned_to_mov[alignment_index]

            # Update the residue mapping
            residue_mapping[ref_seqid] = mov_seqid


    return residue_mapping, len(residue_mapping) / len(ref_insertions)

def read_file_to_string(path):
    with open(path, 'r') as f:
        return f.read()


def get_alignment(ref_chain, prediction_chain):

    polymer1 = ref_chain.get_polymer()
    polymer2 = prediction_chain.get_polymer()
    ptype = polymer1.check_polymer_type()
    sup = gemmi.calculate_superposition(polymer1, polymer2, ptype, gemmi.SupSelect.CaP)

    # rprint(f'\t\t{ref_chain.name} - {prediction_chain.name}: {round(sup.rmsd,2)}')

    if sup.rmsd < 2:

        return sup.transform
    else:
        return None

def tranform_ligand(prediction_chain, alignment):
    
    for res in prediction_chain:
        if res.name in ['LIG', 'XXX']:
            return res

    else:
        return None
    ...

def p2(x, y):
    return np.linalg.norm(x.flatten() - y.flatten())

def get_centroid(res):
    poss = []
    for atom in res:
        pos = atom.pos
        poss.append([pos.x, pos.y, pos.z])

    return np.mean(poss, axis=0)

def get_closest_event(transformed_lig, event_table):
    centroid = get_centroid(transformed_lig)
    distances = {
        _row['event_idx']: p2(centroid, np.array([_row['x'], _row['y'], _row['z']])) for _idx, _row in event_table.iterrows()}
    closest = min(distances, key=lambda _event_idx: distances[_event_idx])
    return closest, distances[closest]

def fft(reflections, size):
    for F, PHI in constants.COMMON_F_PHI_LABEL_PAIRS:
        try:
            return reflections.transform_f_phi_to_map(F, PHI, exact_size = size)
        except:
            continue

    raise Exception()

def get_mask(xmap, res):
    # Get new grid
    mask = gemmi.FloatGrid(xmap.nu, xmap.nv, xmap.nw)
    mask.set_unit_cell(xmap.unit_cell)
    mask.spacegroup = xmap.spacegroup

    # Get mask
    for atom in res:
        mask.set_points_around(atom.pos, radius=1.2, value=1)


    return mask

def get_rscc(transformed_lig, dataset_st, reflections):
    # Get the ligand prediction
    dencalc = gemmi.DensityCalculatorX()
    rprint(f'Structure Resolution: {dataset_st.resolution}')
    rprint(f'Reflections reslolution: {reflections.resolution_high()}')
    dencalc.d_min = reflections.resolution_high()
    dencalc.rate = 3.0
    dencalc.grid.setup_from(dataset_st)
    mdl = gemmi.Model(0)
    chain = gemmi.Chain('A')
    chain.add_residue(transformed_lig)
    mdl.add_chain(chain)
    dencalc.put_model_density_on_grid(mdl)

    # Get the dataset maps
    xmap = fft(reflections, size=[dencalc.grid.nu, dencalc.grid.nv, dencalc.grid.nw])

    # Assertation
    assert (xmap.nu, xmap.nv, xmap.nw) == (dencalc.grid.nu, dencalc.grid.nv, dencalc.grid.nw)

    # Get the ligand mask
    mask = get_mask(xmap, transformed_lig)

    # Get correlation
    mask_arr = (np.array(mask) != 0)
    prediction_arr = np.array(dencalc.grid)[mask_arr]
    xmap_arr = np.array(xmap)[mask_arr]

    return np.sum((prediction_arr - np.mean(prediction_arr)) * (xmap_arr - np.mean(xmap_arr))) / np.sqrt( np.sum( np.square((prediction_arr - np.mean(prediction_arr)))) * np.sum(np.square(xmap_arr - np.mean(xmap_arr))))

    ...


def format_data(rsccs, event_table):
    rprint(rsccs)
    records = []
    for (dtag, smiles, ref_chain, prediction_chain), info in rsccs.items():
        record = {
            'dataset': dtag,
            'dataset_st_path': str(info['dataset_st_path'].resolve()),
            'dataset_reflections_path': str(info['dataset_reflections_path'].resolve()),
            'canonical_smiles': smiles,
            'dataset_chain': ref_chain,
            'prediction_chain': prediction_chain, 
            'prediction_st_path': str(info['prediction_st_path'].resolve()),
            'prediction_compound_path': str(info['prediction_compound_path'].resolve()),
            'prediction_res': info['prediction_lig_residue'],
            'closest_event_idx': info['closest_event'],
            'event_distance': round(info['distance'], 2),
            'rscc': round(info['rscc'], 2),
        }
        records.append(record)

    return pd.DataFrame(records)



    ...


def get_best_rscc(rsccs):
    best = min(rsccs, key=lambda _key: rsccs[_key]['rscc'])
    return best, rsccs[best]


def score_events_vs_pose_predictions(
    pandda_dir: Path,
    prediction_dir: Path,
    output_file,
    total=True  # Assert that every prediction has at least one experiment
):
    # Get PanDDA FS model
    pandda_output = PanDDAOutput.from_existing(Path(pandda_dir))
    rprint(f'### Processed datasets')
    rprint(pandda_output.processed_datasets)
    
    # Get PanDDA Events
    event_table = pd.read_csv(pandda_output.analyses_dir / constants.PANDDA_INSPECT_EVENTS_PATH)
    rprint(f'### Event Table')
    rprint(event_table)

    # Get prediction FS model
    predictions = {}
    for prediction_dir in prediction_dir.glob('*'):
        if prediction_dir.is_dir():
            # Get the prediction
            possible_structures = list(prediction_dir.glob('*.pdb')) + list(prediction_dir.glob('*.cif')) + list(prediction_dir.glob('*.mmcif'))
            if len(possible_structures) != 0:
                structure = possible_structures[0]
            else:
                raise Exception(f'No smiles in dir: {prediction_dir}')

            # Get the smiles
            possible_smiles = list(prediction_dir.glob('*.smiles'))
            if len(possible_smiles) != 0:
                smiles = possible_smiles[0]
            else:
                raise Exception(f'No smiles in dir: {prediction_dir}')

            predictions[prediction_dir.name] = {'structure_file': structure, 'compound_file': smiles}

    # Get data for each PanDDA 2 dataset
    datasets = {}
    for dtag, dataset_dir in pandda_output.processed_datasets.items():
        datasets[dtag] = {}
        datasets[dtag]['structure_file'] = dataset_dir / constants.PANDDA_PDB_FILE.format(dtag)
        datasets[dtag]['reflection_file'] = dataset_dir / constants.PANDDA_MTZ_FILE.format(dtag)

        datasets[dtag]['structure'] = gemmi.read_structure(str(datasets[dtag]['structure_file']))
        datasets[dtag]['reflections'] = gemmi.read_mtz_file(str(datasets[dtag]['reflection_file']))
                
        datasets[dtag]['compounds'] = []
        for compound_file in (dataset_dir / 'ligand_files').glob('*.smiles'):
            rprint(f'\tCompound file: {compound_file}')
            canonical_compound = Chem.MolToSmiles(Chem.MolFromSmiles(read_file_to_string(compound_file)))
            datasets[dtag]['compounds'].append(canonical_compound)

    # For each prediction
    rsccs = {}
    for prediction in predictions:
        structure_file, compound_file = predictions[prediction]['structure_file'], predictions[prediction]['compound_file']
        prediction_structure = gemmi.read_structure(str(structure_file))

        # Check if any smiles match any predictions
        compound = read_file_to_string(compound_file)
        canonical_compound = Chem.MolToSmiles(Chem.MolFromSmiles(compound))

        prediction_rsccs = {}

        for dtag in [_dtag for _dtag in datasets if (canonical_compound in datasets[dtag]['compounds'])]:      
            reflections = datasets[dtag]['reflections']  
            # If so, align ligands based on each chain sequence alignment transform
            for ref_chain, prediction_chain in itertools.product(datasets[dtag]['structure'][0], prediction_structure[0]):
                # Get chain alignment
                transform = get_alignment(ref_chain, prediction_chain)
                if transform is None:
                    # rprint(f'\t\t\tSKIPPING - NO ALIGNMENT!')
                    continue

                # If possible perform transform (including ligand residues)
                transformed_lig = tranform_ligand(prediction_chain, transform)
                if transformed_lig is None:
                    # rprint(f'\t\t\tSKIPPING - NO LIGAND!')
                    continue
                
                # Associate with an event, if possible
                closest_event, distance = get_closest_event(
                    transformed_lig, 
                    event_table[event_table['dtag'] == dtag],
                    )
                rprint(f'\tClosest event: {closest_event} - distance {round(distance, 2)}')

                # Calulcate RSCCs
                rscc = get_rscc(
                    transformed_lig, 
                    datasets[dtag]['structure'], 
                    reflections)
                prediction_rsccs[(dtag, canonical_compound, ref_chain.name, prediction_chain.name)] = {
                    'rscc': rscc,
                    'closest_event': closest_event,
                    'distance': distance,
                    'dataset_st_path': datasets[dtag]['structure_file'],
                    'dataset_reflections_path': datasets[dtag]['reflection_file'],
                    'prediction_st_path': predictions[prediction]['structure_file'], 
                    'prediction_compound_path': predictions[prediction]['compound_file'],
                    'prediction_lig_residue': transformed_lig.seqid.num,
                }

                rprint(f'RSCC: {round(rscc, 2)}')

            # Get best RSCC over transforms
            key, rscc = get_best_rscc(prediction_rsccs, )
            rsccs[key] = rscc

    # Format data for output
    df = format_data(rsccs, event_table)
    df.to_csv(output_file)
    print(output_file)
    print(df)

    # 
    ...