"""PRANCE run against a fake robot that records every command, checked against the lagoon config.

Each lagoon gets its own dilution rate and punishment-strain (PP) fraction; the recorded pipetting
must apply exactly those, with every lagoon handled by its own tips.
"""
import re
import unittest
from collections import defaultdict
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np

from prance.ham_utils import configure_logging
from prance.hamilton import TestHamiltonInterface
from prance.lagoon import StaticStringency
from protocols import protocol_prance

NUM_ROUNDS = 2
ROWS = 'ABCDEFGH'


class RecordingHamiltonInterface(TestHamiltonInterface):

    def __init__(self):
        super().__init__()
        self.commands = []

    def send_command(self, template=None, block_until_sent=False, *args, **cmd_dict):
        name = template.cmd_name if template is not None else cmd_dict['command']
        self.commands.append((name, cmd_dict))
        return super().send_command(template, block_until_sent, *args, **cmd_dict)


def parse_positions(labware_positions: str):
    """'dwp_lagoon, A1;dwp_lagoon, B1' -> [('dwp_lagoon', 'A1'), ('dwp_lagoon', 'B1')]"""
    return [tuple(p.strip() for p in pos.split(',')) for pos in labware_positions.split(';')]


def well_of_tip(tip_index: str):
    """Tips are numbered down the columns: 1 = A1, 9 = A2."""
    i = int(tip_index) - 1
    return f'{ROWS[i % 8]}{i // 8 + 1}'


def well_index(well: str):
    return ROWS.index(well[0]), int(well[1:]) - 1


def transfers(commands):
    """Pairs every aspirate with the dispense after it: (tips, source wells, dest wells, volumes) per transfer."""
    out, tips, source = [], None, None
    for name, cmd in commands:
        if name == 'channelTipPickUp':
            tips = parse_positions(cmd['labwarePositions'])
        elif name == 'channelAspirate':
            source = parse_positions(cmd['labwarePositions'])
        elif name == 'channelDispense':
            out.append((tips, source, parse_positions(cmd['labwarePositions']), list(cmd['volumes'])))
    return out


def per_well_config():
    config = protocol_prance.load_lagoon_config(Path('run_config/lagoon_config.json'))
    rows, cols = np.meshgrid(np.arange(8), np.arange(config['num_cols']), indexing='ij')
    config['lagoon_dilution_rate'] = (0.3 + 0.05 * rows).round(2).tolist()
    config['pp_concentration'] = (cols / (config['num_cols'] - 1)).round(2).tolist()
    return config


class ProtocolDryRunTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.config = per_well_config()
        cls.ham = RecordingHamiltonInterface()
        with patch('time.sleep'):
            err = protocol_prance.run_protocol(
                cls.ham, MagicMock(), MagicMock(), simulate=True, num_prance_rounds=NUM_ROUNDS,
                run_dir=configure_logging(testing=True), lagoon_config=cls.config,
                stringency=StaticStringency(cls.config), init_growth_time=0, use_pp=True, bact_pregrow=True)
        assert err is None, err
        cls.transfers = transfers(cls.ham.commands)

    def volumes_into(self, dest_labware, source_labware):
        """Per round: {well: volume} moved from source_labware into dest_labware."""
        rounds, current = [], {}
        for _, source, dest, vols in self.transfers:
            if dest[0][0] != dest_labware or source[0][0] != source_labware:
                continue
            for (_, well), vol in zip(dest, vols):
                if well in current:
                    rounds.append(current)
                    current = {}
                current[well] = vol
        rounds.append(current)
        return rounds

    def expected_dilution_volumes(self, take_sample):
        d_vol = np.array(self.config['lagoon_dilution_rate']) * self.config['lagoon_well_volume']
        if take_sample:
            d_vol = np.maximum(d_vol, self.config['sample_volume'])
        return d_vol

    def assert_volumes(self, measured: dict, expected: np.ndarray):
        nonzero = {w: v for w, v in measured.items() if v > 0}
        for well, vol in nonzero.items():
            self.assertAlmostEqual(vol, expected[well_index(well)], places=6, msg=well)
        expected_wells = {f'{ROWS[r]}{c + 1}' for r, c in zip(*np.nonzero(expected))}
        self.assertEqual(set(nonzero), expected_wells)

    def test_lagoons_are_diluted_at_their_configured_rate(self):
        rounds = self.volumes_into('dwp_lagoon', 'dwp_induction')
        self.assertEqual(len(rounds), NUM_ROUNDS)
        # the first PRANCE round takes a sample, which removes at least the sample volume
        self.assert_volumes(rounds[0], self.expected_dilution_volumes(take_sample=True))
        self.assert_volumes(rounds[1], self.expected_dilution_volumes(take_sample=False))

    def test_host_cells_are_mixed_at_the_configured_pp_fraction(self):
        pp = np.array(self.config['pp_concentration'])
        ap_rounds = self.volumes_into('dwp_induction', 'dwp_ap_incubator')
        pp_rounds = self.volumes_into('dwp_induction', 'dwp_pp_incubator')
        self.assertEqual(len(ap_rounds), NUM_ROUNDS)
        self.assertEqual(len(pp_rounds), NUM_ROUNDS)
        for take_sample, ap, pp_vols in zip([True, False], ap_rounds, pp_rounds):
            d_vol = self.expected_dilution_volumes(take_sample)
            self.assert_volumes(ap, d_vol * (1 - pp))
            self.assert_volumes(pp_vols, d_vol * pp)

    def test_every_lagoon_has_its_own_tips(self):
        lagoon_touches = 0
        for tips, source, dest, _ in self.transfers:
            for (tip_rack, tip), (src_labware, src_well), (dest_labware, dest_well) in zip(tips, source, dest):
                for labware, well in [(src_labware, src_well), (dest_labware, dest_well)]:
                    if labware == 'dwp_lagoon':
                        lagoon_touches += 1
                        self.assertIn(tip_rack, {'tips_lagoon', 'tips_induction'})
                        self.assertEqual(well_of_tip(tip), well)
        self.assertGreater(lagoon_touches, 0)

    def test_induction_tips_are_bleached_and_rinsed_every_round(self):
        washes = defaultdict(list)
        for tips, source, _, _ in self.transfers:
            if source[0][0] in {'res_bleach', 'res_water1'} and tips[0][0] == 'tips_induction':
                for _, tip in tips:
                    washes[well_of_tip(tip)].append(source[0][0])
        num_cols = self.config['num_cols']
        self.assertEqual(len(washes), 8 * num_cols)
        for well, steps in washes.items():
            self.assertEqual(steps, ['res_bleach', 'res_water1'] * NUM_ROUNDS, well)


if __name__ == '__main__':
    unittest.main()
