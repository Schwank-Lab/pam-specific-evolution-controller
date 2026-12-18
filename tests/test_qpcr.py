import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from controller import qpcr

ROWS_384 = 'ABCDEFGHIJKLMNOP'


def write_export(path, ct_of_well):
    """A qPCR export as the instrument writes it: a title line, then one tab-separated row per well."""
    wells = [f'{r}{c}' for c in range(1, 25) for r in ROWS_384]
    df = pd.DataFrame({'Include': True, 'Color': 255, 'Pos': wells, 'Name': 'Sample',
                       'Cp': [ct_of_well(w) for w in wells]})
    with open(path, 'w') as f:
        f.write('Experiment: test\n')
        df.to_csv(f, sep='\t', index=False)


def ct_of_well(well):
    """Encodes the position: row index * 100 + column."""
    return ROWS_384.index(well[0]) * 100 + int(well[1:])


class QpcrTest(unittest.TestCase):

    def test_demultiplexes_four_interleaved_plates(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'export.txt'
            write_export(path, ct_of_well)
            plates = qpcr.demultiplex_qpcr_plate(qpcr.read_qpcr_plate(path), num_cols=12)
        # Plate1 = odd 384-rows, left half; Plate2 = even rows, left; Plate3/4 = the right half.
        for name, row_offset, col_offset in [('Plate1', 0, 0), ('Plate2', 1, 0), ('Plate3', 0, 12), ('Plate4', 1, 12)]:
            plate = plates[name]
            self.assertEqual(plate.shape, (8, 12))
            self.assertEqual(list(plate.index), list('ABCDEFGH'))
            for r in range(8):
                for c in range(12):
                    self.assertEqual(plate.iloc[r, c], (2 * r + row_offset) * 100 + c + 1 + col_offset)

    def test_unamplified_wells_are_nan(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'export.txt'
            write_export(path, lambda w: '' if w == 'A1' else 20)
            plates = qpcr.demultiplex_qpcr_plate(qpcr.read_qpcr_plate(path), num_cols=12)
        self.assertTrue(np.isnan(plates['Plate1'].loc['A', 1]))
        self.assertEqual(plates['Plate1'].loc['B', 1], 20)


if __name__ == '__main__':
    unittest.main()
