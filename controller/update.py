"""Daily stringency update: two qPCR measurements in, the next lagoon config out.

From the Ct change between the previous and the current measurement, and the dilution applied in
between, it estimates each lagoon's phage propagation rate. It then picks the dilution rate that
would bring the titer to the target Ct by the next measurement. When that dilution would leave the
workable range, the punishment-strain (PP) fraction moves instead (Supplementary Text 2).

    python -m controller.update \\
        --config run_config/lagoon_config.json \\
        --ct-previous qpcr/day1_plate1.csv --ct-current qpcr/day2_plate1.csv \\
        --rounds-since-previous 24 --rounds-until-next 24 --target-ct 20 \\
        --out run_config/lagoon_config_day2.json

Ct files are plates as written by `python -m controller.qpcr`: rows A-H, one column per lagoon
column. Everything else in the config is carried over unchanged.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import plates, stringency


def prance_fraction_to_dilution_factor(fraction):
    """The robot's per-round dilution is the fraction of lagoon volume replaced; the controller uses
    the factor D by which the phage are diluted."""
    return 1 / (1 - fraction)


def dilution_factor_to_prance_fraction(D):
    return 1 - 1 / D


def read_ct_plate(path: Path, num_cols: int) -> pd.DataFrame:
    cts = pd.read_csv(path, index_col=0)
    assert cts.shape == (8, num_cols), f'{path}: expected 8 x {num_cols} Ct values, got {cts.shape}'
    return plates.create_plate(cts.to_numpy(dtype=float))


def next_stringency(config: dict, ct_previous: pd.DataFrame, ct_current: pd.DataFrame,
                    rounds_since_previous: int, rounds_until_next: int, ct_target: float):
    """Returns the next round's (dilution fraction, PP fraction) per lagoon, as 8 x num_cols arrays."""
    assert rounds_since_previous > 0 and rounds_until_next > 0
    fraction = np.array(config['lagoon_dilution_rate'])
    pp_fraction = np.array(config['pp_concentration'])
    assert fraction.shape == pp_fraction.shape == ct_current.shape == ct_previous.shape

    D = plates.create_plate(prance_fraction_to_dilution_factor(fraction))
    total_dilution = stringency.calculate_total_dilution(D, rounds_since_previous)
    growth_rate = stringency.estimate_phage_propagation(
        ct_previous, ct_current, total_dilution, rounds_since_previous)
    D_target = stringency.calculate_dilution_rate(growth_rate, ct_current, ct_target, rounds_until_next)
    D_next, pp_next = stringency.adjust_pp_fraction_and_dr(
        D_target.to_numpy(), pp_fraction, ct_current.to_numpy())
    return dilution_factor_to_prance_fraction(D_next).round(2), pp_next.round(2)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', type=Path, required=True, help='Lagoon config the robot ran since the previous measurement.')
    parser.add_argument('--ct-previous', type=Path, required=True, help='Ct plate of the previous measurement.')
    parser.add_argument('--ct-current', type=Path, required=True, help='Ct plate of the current measurement.')
    parser.add_argument('--rounds-since-previous', type=int, required=True, help='PRANCE rounds between the two measurements.')
    parser.add_argument('--rounds-until-next', type=int, required=True, help='PRANCE rounds until the next measurement.')
    parser.add_argument('--target-ct', type=float, required=True, help='Ct to steer every lagoon towards.')
    parser.add_argument('--out', type=Path, required=True, help='Where to write the next lagoon config.')
    args = parser.parse_args()
    assert args.out != args.config, 'Write the next config to a new file, so the one the robot ran is kept.'

    config = json.loads(args.config.read_text())
    num_cols = config['num_cols']
    fraction, pp_fraction = next_stringency(
        config, read_ct_plate(args.ct_previous, num_cols), read_ct_plate(args.ct_current, num_cols),
        args.rounds_since_previous, args.rounds_until_next, args.target_ct)

    config['lagoon_dilution_rate'] = fraction.tolist()
    config['pp_concentration'] = pp_fraction.tolist()
    args.out.write_text(json.dumps(config, indent=4))
    print(f'Wrote {args.out}')


if __name__ == '__main__':
    main()
