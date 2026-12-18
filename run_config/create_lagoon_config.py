#!/usr/bin/env python3
"""Writes a lagoon config with one dilution rate and one PP fraction for every lagoon, to start a campaign.

Later configs come from `python -m controller.update`, which sets them per lagoon.
"""
import json
import numpy as np
from pathlib import Path
import argparse

def pace_to_prance_dilution_rate(dilution_rate):
    """Convert a dilution rate in volumes/hour to a prace dilution rate."""
    return (1 - 1 / np.exp(dilution_rate))


def custom_json_dump(obj, indent=4):
    """Custom JSON dump function to handle 2D lists row-wise."""
    if isinstance(obj, list) and all(isinstance(row, list) for row in obj):  # Check for 2D list
        return "[\n" + ",\n".join(f"{' ' * (indent + 1)}{json.dumps(row)}" for row in obj) + f"\n{' ' * indent}]"
    elif isinstance(obj, dict):  # Recursively format dictionaries
        formatted_items = [
            f'{" " * indent}"{key}": {custom_json_dump(value, indent + 4)}'
            for key, value in obj.items()
        ]
        return "{\n" + ",\n".join(formatted_items) + f"\n{' ' * (indent - 4)}}}"
    return json.dumps(obj)


def main():
    parser = argparse.ArgumentParser(description="Generate lagoon configuration JSON.")
    parser.add_argument(
        "--config-path",
        type=Path,
        default=Path("run_config/lagoon_config.json"),
        help="Path to save the lagoon configuration JSON file.",
    )
    parser.add_argument(
        "--pp-fraction",
        "--pp",
        dest="pp_frac",
        type=float,
        required=True,
        help="PP fraction value to fill the pp_frac_list.",
    )

    parser.add_argument(
        "--dilution", 
        "-d",
        "--dilution-rate",
        dest="dilution_rate",
        type=float,
        required=True,
        help="Dilution rate in volumes/hour.",
    )

    parser.add_argument(
        '--num-cols',
        type=int,
        default=8,
        help='Number of columns in the plate.',
        dest='num_cols'
    )

    parser.add_argument(
        '--ara-conc',
        type=float,
        default=0.2,
        dest='ara_conc',
        help='Arabinose concentration in the lagoon. Concentration of 0 means no arabinose will be added'
    )

    args = parser.parse_args()

    num_cols = args.num_cols
    dil_constant = pace_to_prance_dilution_rate(args.dilution_rate)
    dil_rate_list = np.full((8, num_cols), dil_constant).round(2).tolist()
    
    pp_frac_list = np.full((8, num_cols), args.pp_frac).round(2).tolist()

    measurements = [
        ("lagoon_od", "run_config/TestPlateReaderExpOD600.xpt"),
    ]

    lagoon_config = {
        "lagoon_well_volume": 500,
        "sample_volume": 250,
        "sample_plate_type": 2,
        "lagoon_dilution_rate": dil_rate_list,
        "pp_concentration": pp_frac_list,
        "ara_conc": args.ara_conc,
        "induction_time_mins": 10,
        "num_cols": num_cols,
        "hhs_temp": 37,
        "hhs_rpm": 550,
        "induction_rpm": 300,
        "measurements": measurements,
    }

    args.config_path.parent.mkdir(parents=True, exist_ok=True)
    args.config_path.write_text(custom_json_dump(lagoon_config, indent=4))
    print(custom_json_dump(lagoon_config, indent=4))
    print(f"Configuration written to {args.config_path}")

if __name__ == "__main__":
    main()