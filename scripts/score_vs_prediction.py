"""
Score a PanDDA result vs a set of predicted ligand poses

This requires first matching predictions to compounds to experiment results 
i.e. determining which predicted compound pose is associated with which dataset

We assert a smiles match for this - the smiles PanDDA picked up MUST be canonically 
identical to the one associated with a pose

Chemistry/Pose data is supplies in a directroy format - each dir is a chemical
and its predicted pose

Sequence alignments are determined for each chain and then the ligand is transformed 
with that chain and density tested for RSCC. The best result over all alignments/transforms
is returned. 
"""
import argparse

from pandda_gemmi.score_vs_prediction import score_events_vs_pose_predictions

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--pandda_dir')
    parser.add_argument('--prediction_dir')
    parser.add_argument('--output_file')

    args = parser.parse_args()

    score_events_vs_pose_predictions(
        args.pandda_dir,
        args.prediction_dir,
        args.output_file
    )