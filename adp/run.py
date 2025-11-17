import argparse
import json
import sys
from pathlib import Path
from typing import Dict, Any

import numpy as np
import pandas as pd

from .DosePredictor import DosePredictor


def run_single_prediction(predictor: DosePredictor) -> Dict[str, Any]:
    """Run prediction and return results as dictionary.
    
    Args:
        predictor: DosePredictor instance
        
    Returns:
        Dictionary with all prediction results
    """
    predictor.predict()
    
    results = {
        'animal': predictor.animal,
        'pk_model': predictor.pk_model,
        'parent_weight': predictor.parent_weight,
        'bioavailability': predictor.bioavailability,
        'absorption_rate_constant': predictor.absorption_rate_constant,
        'human_fraction_unbound': predictor.human_fraction_unbound,
        'animal_fraction_unbound': predictor.animal_fraction_unbound,
        'target_concentration': predictor.target_concentration,
        'in_vitro_potency_uM': predictor.in_vitro_potency_uM,
        'pk_target': predictor.pk_target,
        'tau': predictor.tau,
        'time_t': predictor.time_t,
        'is_single_dose': predictor.is_single_dose,
        'human_v1_L_per_kg': predictor.human_v1_L_per_kg,
        'human_v1_L': predictor.human_v1_L,
        'human_cl_L_per_hr_per_kg': predictor.human_cl_L_per_hr_per_kg,
        'human_cl_L_per_hr': predictor.human_cl_L_per_hr,
        'volume_ligand_efficiency': predictor.volume_ligand_efficiency,
        'elimination_rate_constant': predictor.elimination_rate_constant,
        'target_dose_mg': predictor.target_dose_mg,
        'time_to_max_concentration': predictor.time_to_max_concentration,
        'max_concentration': predictor.max_concentration,
        'mean_residence_time': predictor.mean_residence_time,
        'half_life': predictor.half_life,
        'auc_tau': predictor.auc_tau,
        'auc_infinity': predictor.auc_infinity,
        'execution_comments': '; '.join(predictor.execution_comments) if predictor.execution_comments else '',
    }
    
    # Replace NaN values with None for JSON compatibility
    for key, value in results.items():
        if isinstance(value, (float, np.float64, np.float32)) and np.isnan(value):
            results[key] = None

    if predictor.pk_model == "two_comp":
        results.update({
            'human_v2_L_per_kg': predictor.human_v2_L_per_kg,
            'human_v2_L': predictor.human_v2_L,
            'human_cl2_L_per_hr_per_kg': predictor.human_cl2_L_per_hr_per_kg,
            'human_cl2_L_per_hr': predictor.human_cl2_L_per_hr,
        })
        # Also check for NaN in two_comp fields
        for key in ['human_v2_L_per_kg', 'human_v2_L', 'human_cl2_L_per_hr_per_kg', 'human_cl2_L_per_hr']:
            value = results[key]
            if isinstance(value, (float, np.float64, np.float32)) and np.isnan(value):
                results[key] = None

    return results


def print_prediction_summary(results: Dict[str, Any]) -> None:
    """Print prediction results in human-readable format.
    
    Args:
        results: Dictionary with prediction results
    """
    print("\n" + "=" * 70)
    print("DOSE PREDICTION RESULTS")
    print("=" * 70)

    for key, value in results.items():
        if value is None:
            print(f"{key}: N/A")
        elif isinstance(value, float):
            if key == 'max_concentration':
                print(f"{key}: {value:.4f}")
            else:
                print(f"{key}: {value:.2f}")
        elif isinstance(value, bool):
            print(f"{key}: {value}")
        elif isinstance(value, str):
            print(f"{key}: {value}")
        elif isinstance(value, list):
            print(f"{key}: {'; '.join(value)}")
        else:
            print(f"{key}: {value}")

    print("=" * 70)


def run_command_line_prediction(args: argparse.Namespace) -> None:
    """Run prediction from command-line arguments.
    
    Args:
        args: Parsed command-line arguments
    """
    kwargs = {}
    
    for param in ['animal', 'pk_model', 'parent_weight', 'bioavailability',
                  'absorption_rate_constant', 'human_fraction_unbound',
                  'animal_fraction_unbound', 'target_concentration',
                  'in_vitro_potency_uM', 'pk_target', 'tau', 'time_t',
                  'is_single_dose', 'animal_v1_L_per_kg', 'animal_v2_L_per_kg',
                  'animal_cl_L_per_hr_per_kg', 'animal_cl2_L_per_hr_per_kg',
                  'human_v1_L_per_kg', 'human_v2_L_per_kg',
                  'human_cl_L_per_hr_per_kg', 'human_cl2_L_per_hr_per_kg']:
        value = getattr(args, param, None)
        if value is not None:
            kwargs[param] = value
    
    predictor = DosePredictor(**kwargs)
    results = run_single_prediction(predictor)
    print_prediction_summary(results)


def run_json_batch_prediction(input_json_path: str, output_json_path: str) -> None:
    """Run batch predictions from JSON input file.
    
    Args:
        input_json_path: Path to JSON file with list of parameter dictionaries
        output_json_path: Path to save results JSON file
    """
    with open(input_json_path, 'r') as f:
        input_data = json.load(f)
    
    if not isinstance(input_data, list):
        raise ValueError("Input JSON must contain a list of parameter dictionaries")
    
    results = []
    for i, params in enumerate(input_data):
        print(f"\nProcessing entry {i+1}/{len(input_data)}...", end=" ")
        try:
            predictor = DosePredictor(**params)
            result = run_single_prediction(predictor)
            results.append(result)
            print("✓")
        except Exception as e:
            print(f"✗ Error: {e}")
            results.append({'error': str(e), **params})
    
    Path(output_json_path).parent.mkdir(parents=True, exist_ok=True)
    with open(output_json_path, 'w') as f:
        json.dump(results, f, indent=2, default=lambda x: None if (isinstance(x, (float, np.float64, np.float32)) and np.isnan(x)) else (float(x) if isinstance(x, (np.float64, np.float32)) else x))

    print(f"\n✓ Results saved to: {output_json_path}")


def run_csv_batch_prediction(input_csv_path: str, output_csv_path: str) -> None:
    """Run batch predictions from CSV input file.
    
    Args:
        input_csv_path: Path to CSV file with parameter columns
        output_csv_path: Path to save results CSV file
    """
    df_input = pd.read_csv(input_csv_path)
    
    results = []
    for i, row in df_input.iterrows():
        print(f"\nProcessing row {i+1}/{len(df_input)}...", end=" ")
        try:
            params = row.to_dict()
            params = {k: v for k, v in params.items() if pd.notna(v)}
            
            predictor = DosePredictor(**params)
            result = run_single_prediction(predictor)
            results.append(result)
            print("✓")
        except Exception as e:
            print(f"✗ Error: {e}")
            result = {'error': str(e)}
            result.update(row.to_dict())
            results.append(result)
    
    df_output = pd.DataFrame(results)
    Path(output_csv_path).parent.mkdir(parents=True, exist_ok=True)
    df_output.to_csv(output_csv_path, index=False)
    
    print(f"\n✓ Results saved to: {output_csv_path}")


def build_arg_parser() -> argparse.ArgumentParser:
    """Build argument parser for ADP CLI."""
    parser = argparse.ArgumentParser(
        description="ADP - Automated Dose Prediction",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Single prediction from command line
  adp --animal RAT --pk-model one_comp --parent-weight 450.5 --bioavailability 0.85 \\
      --absorption-rate-constant 0.5 --human-fraction-unbound 0.1 \\
      --animal-fraction-unbound 0.15 --target-concentration 1.0 \\
      --in-vitro-potency-uM 0.05 --pk-target Ctrough --tau 24.0 --time-t 24.0 \\
      --animal-v1-L-per-kg 2.5 --animal-cl-L-per-hr-per-kg 0.8

  # Batch prediction from JSON
  adp --input-json compounds.json --output-json results.json

  # Batch prediction from CSV
  adp --input-csv compounds.csv --output-csv results.csv
"""
    )
    
    parser.add_argument('--animal', type=str, help='Source animal species (RAT, DOG, MONKEY, MOUSE)')
    parser.add_argument('--pk-model', type=str, choices=['one_comp', 'two_comp'], help='PK model type')
    parser.add_argument('--parent-weight', type=float, help='Molecular weight (g/mol)')
    parser.add_argument('--bioavailability', type=float, help='Bioavailability (0-1)')
    parser.add_argument('--absorption-rate-constant', type=float, help='ka (1/hr)')
    parser.add_argument('--human-fraction-unbound', type=float, help='Human fu (0-1)')
    parser.add_argument('--animal-fraction-unbound', type=float, help='Animal fu (0-1)')
    parser.add_argument('--target-concentration', type=float, help='Target concentration (μM)')
    parser.add_argument('--in-vitro-potency-uM', type=float, help='EC50/IC50 (μM)')
    parser.add_argument('--pk-target', type=str, choices=['Ctrough', 'Cssavg'], help='PK target metric')
    parser.add_argument('--tau', type=float, help='Dosing interval (hr)')
    parser.add_argument('--time-t', type=float, help='Time for target evaluation (hr)')
    parser.add_argument('--is-single-dose', action='store_true', help='Single dose (default: steady-state)')
    parser.add_argument('--animal-v1-L-per-kg', type=float, help='Animal V1 (L/kg)')
    parser.add_argument('--animal-v2-L-per-kg', type=float, help='Animal V2 (L/kg)')
    parser.add_argument('--animal-cl-L-per-hr-per-kg', type=float, help='Animal CL (L/hr/kg)')
    parser.add_argument('--animal-cl2-L-per-hr-per-kg', type=float, help='Animal CL2 (L/hr/kg)')
    parser.add_argument('--human-v1-L-per-kg', type=float, help='Human V1 (L/kg)')
    parser.add_argument('--human-v2-L-per-kg', type=float, help='Human V2 (L/kg)')
    parser.add_argument('--human-cl-L-per-hr-per-kg', type=float, help='Human CL (L/hr/kg)')
    parser.add_argument('--human-cl2-L-per-hr-per-kg', type=float, help='Human CL2 (L/hr/kg)')
    
    parser.add_argument('--input-json', type=str, help='Input JSON file path (list of parameter dicts)')
    parser.add_argument('--output-json', type=str, help='Output JSON file path')
    
    parser.add_argument('--input-csv', type=str, help='Input CSV file path (rows with parameter columns)')
    parser.add_argument('--output-csv', type=str, help='Output CSV file path')
    
    return parser


def main():
    """Main entry point for the adp console script."""
    parser = build_arg_parser()
    args = parser.parse_args()
    
    try:
        if args.input_json and args.output_json:
            run_json_batch_prediction(args.input_json, args.output_json)
        
        elif args.input_csv and args.output_csv:
            run_csv_batch_prediction(args.input_csv, args.output_csv)
        
        elif args.animal:
            run_command_line_prediction(args)
        
        else:
            parser.print_help()
            sys.exit(1)
    
    except Exception as e:
        print(f"\nError: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
