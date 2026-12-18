"""Reading Ct values from a 384-well qPCR export into 96-well lagoon plate layouts."""
import numpy as np
import pandas as pd

from . import plates

def convert_to_plate_format(df, well_col, val_col, wells, wells_per_col=16, rename=True):
    df = df.copy()
    df[val_col] = df[val_col].astype(float)
    df['row'] = df[well_col].str.slice(stop=1)
    letter_to_number = {chr(i + 65): i for i in range(16)}
    df['row_num'] = df['row'].map(letter_to_number)
    df['col'] = df[well_col].str.split(pat='').str[2:].str.join('').astype(int)
    df['col_num'] = df['col'] - 1
    df['pos'] = df['col_num']*wells_per_col + df['row_num']
    plate_wells = df[df['pos'].isin(wells)]
    plate_map = plate_wells.pivot(index='row', columns='col', values=val_col)
    if rename:
        plate_map.columns = range(1, len(plate_map.columns)+1)
        plate_map.index = [chr(i+65) for i in range(16)]
    return plate_map

def read_qpcr_plate(path):
    """ Parses data from plate reader into Ct format."""
    df = pd.read_csv(path, header=1, sep='\t', index_col=0)
    df['Ct_num'] = pd.to_numeric(df['Cp'], errors='coerce')
    df_plate = convert_to_plate_format(df, 'Pos', 'Ct_num', range(0, 16*24))
    return df_plate

def demultiplex_qpcr_plate(qpcr_plate, num_cols=9):
    plate5 = np.zeros((8, num_cols))
    if qpcr_plate.shape[1] == 24:   
        plate5[:, 0:3] = qpcr_plate.iloc[:16:2, 9:12]
        plate5[:, 3:6] = qpcr_plate.iloc[1:16:2, 9:12]
        plate5[:, 6:9] = qpcr_plate.iloc[:16:2, 21:24]
        if num_cols == 12:
            plate5[:, 9:12]= qpcr_plate.iloc[1:16:2, 21:24] # TODO: super ugly, fix
        plate5 = plates.create_plate(plate5).iloc[:, :num_cols]
    else: 
        plate5 = None

    return {
        'Plate1': plates.set_plate_axes(qpcr_plate.iloc[:16:2, :num_cols]),
        'Plate2': plates.set_plate_axes(qpcr_plate.iloc[1:16:2, :num_cols]),
        'Plate3': plates.set_plate_axes(qpcr_plate.iloc[:16:2, 12:12+num_cols]),
        'Plate4': plates.set_plate_axes(qpcr_plate.iloc[1:16:2, 12:12+num_cols]),
        'Plate5': plate5
    }


def main():
    """Splits a 384-well qPCR export (tab-separated, Ct in column 'Cp') into one Ct plate per lagoon plate."""
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument('export', type=Path, help='qPCR instrument export.')
    parser.add_argument('--num-cols', type=int, required=True, help='Lagoon columns per plate.')
    parser.add_argument('--out-dir', type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    demuxed = demultiplex_qpcr_plate(read_qpcr_plate(args.export), num_cols=args.num_cols)
    for name, cts in demuxed.items():
        if cts is None:
            continue
        cts.to_csv(args.out_dir / f'{name}.csv')
        print(f'Wrote {args.out_dir / name}.csv')


if __name__ == '__main__':
    main()
