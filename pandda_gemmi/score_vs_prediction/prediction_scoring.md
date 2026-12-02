# Prediction Scoring

The script `scripts/score_vs_prediction.py` allows one to compare the results of a fragment screen in PanDDA output to predicted results.

it is invoked as:

```bash
python scripts/score_vs_prediction.py --pandda_dir=<path to pandda output> --prediction_dir=<path to prediction output> --output_file=<path to output csv>

```

In order for the script to work the prediction directory must be formatted as:

```
<prediction_dir>/
    <unique prediction identifier>/
        <compound name>.smiles
        <predicted structure>.pdb
    ...
```

Predicted structures should have one (and only *one*) residues in them called 'LIG' (or 'XXX'). This is the ligand that will be compared against the density. The smiles file should contain only *one* smiles, and it should be for the predicted ligand pose.

This script uses RSCC to score ligands, so may be unreliable when the compound has bound at partial occupancy, especially when it displaces other chemical matter.

The program will output a csv containing:
  * 'dataset': The name of the directory containing the structure/reflections against which the best RSCC was found in `--pandda-dir`
  * 'dataset_st_path': The path to the structure used as a reference model of the density against which RSCC was calulated
  * 'dataset_reflections_path': The path to the reflections against which the RSCC was determined
  * 'canonical_smiles': The canonical smiles of the prediction ligand
  * 'dataset_chain': The chain in the reference pdb used to align the prediction ligand to the density
  * 'prediction_chain': The chain in the prediction pdb used to align the prediction ligand to the density
  * 'prediction_st_path': The path to the prediction structure
  * 'prediction_compound_path': The path to the prediction compound smiles
  * prediction_res': The ligand seqid in the prediction structure that had the RSCC calculated for it against the data
  * 'closest_event_idx': The closest event in the PanDDA output
  * 'event_distance': The distance to the closest event
  * 'rscc': The RSCC of the predicted ligand against the density