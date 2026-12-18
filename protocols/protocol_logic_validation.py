"""PRANCE with a fixed, rising dilution schedule instead of per-well rates from the lagoon config.

Used to validate the selection logic (Fig. 1b): every lagoon starts at 1 volume/hour and gets
0.5 volume/hour more every 3 rounds. Takes the same arguments as protocol_prance.py.
"""
import numpy as np

import prance.ham_utils as ham_utils
from prance.lagoon import ScheduledStringency
from protocols.protocol_prance import main, pace_to_prance_dilution_rate


def logic_validation_stringency_schedule(rnd: int): 
    """ Calculates dilution rate based on prance round. """
    min_dil_rate = 1.0 # volumes/hour
    dil_increment = 0.5 # volumes / hour
    scale_factor = rnd // 3 # increase by 0.5 every rounds.
    dil_rate = min_dil_rate + dil_increment * scale_factor
    dil_rate = pace_to_prance_dilution_rate(dil_rate)
    return ham_utils.create_plate(np.full((8, 12), dil_rate).round(2))


if __name__ == '__main__':
    main(lambda lagoon_config: ScheduledStringency(logic_validation_stringency_schedule))
