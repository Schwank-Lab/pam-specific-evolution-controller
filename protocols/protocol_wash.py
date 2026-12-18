import os, time
import numpy as np
import logging 
from prance.ispy import SpyRecorder
from prance.ham_utils import configure_logging 
from pathlib import Path
import argparse 
import json
from datetime import datetime

from pyhamilton import (HamiltonInterface,  LayoutManager, 
 Plate96, Plate384, Tip96, initialize, tip_pick_up, tip_eject, 
 aspirate, dispense,  oemerr,  tightness_check,  resource_list_with_prefix, normal_logging,
 layout_item, HamiltonError)

from pyhamilton import hhs_set_simulation

from prance.ham_utils import TipRack, Timer
import prance.ham_utils as ham_utils 
import prance.plate_reader as plate_reader
from prance.plate_reader import PlateReader
from prance.plate_storage import PlateStorage
from prance.incubator import HeaterShaker, IncubatorController, IncubatorPipettor, GrowthRateController
from prance.lagoon import Lagoon, ConstantStringency, LagoonController, StaticStringency
import prance.pipetting as pipetting 
from prance.pager import Pager, pager_from_env
from dotenv import load_dotenv
from prance.washing import WashStation
from prance.hamilton import Hamilton, NoTipHandler, InsufficientLiquidHandler



def run_protocol(ham_int: HamiltonInterface, pager: Pager, simulate, wash_ap, wash_pp, wash_induction, wash_lagoon):
    
    ## Load labware

    lmgr = LayoutManager('protocols/deck_prance.lay')
    res_bleach = layout_item(lmgr, Plate96, 'res_bleach')
    res_water1 = layout_item(lmgr, Plate96, 'res_water1')
    ap_sample_tips = layout_item(lmgr, Tip96, 'tips_ap_incubator')
    pp_sample_tips = layout_item(lmgr, Tip96, 'tips_pp_incubator')
    induction_tips = layout_item(lmgr, Tip96, 'tips_induction')
    lagoon_tips = layout_item(lmgr, Tip96, 'tips_lagoon')
    backup_tips_1ml = layout_item(lmgr, Tip96, 'tips_backup')
    backup_tips_rack = TipRack([backup_tips_1ml], state_file='state/prance_tips.json')
    bleach_poss = res_bleach[:, 0]
    water1_poss = res_water1[:, 0]
    logger = logging.getLogger('spcas9ps')


    ## Run protocol
    try:
        logger.info('Setting up the sytem')
        ham = Hamilton(ham_int, simulate=simulate, liquid_tracker=None)
        ham.initialize()
        hhs_set_simulation(ham_int, 1 if simulate else 0)

        washer = WashStation(ham, water_res1=water1_poss, water_res2=None, sds_res=bleach_poss)
        
        if wash_ap:
            logger.info('Washing AP sample tips')
            washer.wash_1ml(ap_sample_tips, n_cols=12)
        if wash_pp:
            logger.info('Washing PP sample tips')
            washer.wash_1ml(pp_sample_tips, n_cols=12)
        if wash_induction:
            logger.info('Washing induction tips')
            washer.wash_1ml(induction_tips, n_cols=12)
        if wash_lagoon:
            logger.info('Washing lagoon tips')
            washer.wash_1ml(lagoon_tips, n_cols=12)
     
    except HamiltonError as err:
        logger.exception('Exception occurred, aborting the run')
        pager.send_error('Exception ocurred, aborting the run')
        return err
   
   
   
         
    
if __name__ == '__main__': 
    load_dotenv()
    pager = pager_from_env()

    # create the top-level parser
    parser = argparse.ArgumentParser()

    # add the arguments
    parser.add_argument("--simulate", action='store_true',
                        help="Boolean flag to simulate. If provided, simulation will be enabled.")

    parser.add_argument("--wash_ap", action='store_true', help="Boolean flag to wash AP sample tips")
    parser.add_argument("--wash_pp", action='store_true', help="Boolean flag to wash PP sample tips")
    parser.add_argument("--wash_induction", action='store_true', help="Boolean flag to wash induction tips")
    parser.add_argument("--wash_lagoon", action='store_true', help="Boolean flag to wash lagoon tips")

    # parse the command line arguments
    args = parser.parse_args()
    run_dir = configure_logging(testing=False, run_dir=None)
    with HamiltonInterface(simulate=True) as ham_int: 
        run_protocol(ham_int, pager, args.simulate, args.wash_ap, args.wash_pp, args.wash_induction, args.wash_lagoon)