import os, time
import numpy as np
import logging 
from prance.ispy import SpyRecorder
from prance.ham_utils import configure_logging 
from pathlib import Path
import argparse 
import json
from datetime import datetime
from dotenv import load_dotenv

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
from prance.lagoon import Lagoon, LagoonController, LagoonStringency, StaticStringency
import prance.pipetting as pipetting 
from prance.pager import Pager, pager_from_env
from prance.washing import WashStation
from prance.hamilton import Hamilton, NoTipHandler, InsufficientLiquidHandler

"""
PRANCE CONFIGURATION
"""

LAGOON_PLATE_STACKS = [2]
LAGOON_FREE_STACKS = [1]
BACT_PLATE_STACKS = [3, 4]
BACT_FREE_STACKS = [5]
BACT_OD_PERCENTILE = 60 # dependson how many medium wells are on the deck.

POS_PP_HHS = 1
POS_AP_HHS = 2
POS_INDUCER_HHS = 3
POS_LAGOON_HHS = 4 

# TODO: ugly, this will have to be ap/pp specific.
od_config = {
    'growth_factor': 3.1, # bacterial growth per dilution interval. 
    'target_od': 0.4, # bacterial density to be reached at the end of each round, *before* dilution.  
    'od_reader_config': str(Path('run_config/TestPlateReaderExpOD600.xpt').resolve())
}

bact_config = {
    'incubator_well_volume': 1000, # in ul
    'dilution_interval_mins': 60,
    'max_dilution_factor': 0.9,
    'hhs_temp': 38, # C
    'hhs_rpm': 750, 
    'num_cols': 12,   
    'bact_od_measure_every': 2, # rounds
    'sample_plate_type': plate_reader.PlateType.TRANSPARENT,
    'sample_volume': 150, # ul
    'lum_measure_every': 4, # rounds
}

ap_config = {} | bact_config | od_config
pp_config = {} | bact_config | od_config 

"""
PRANCE FUNCTIONS
"""

def measurements_to_take(r, config, use_pp): 
    measure_lagoon = r % config['lum_measure_every'] == 0
    measure_ap = r % config['bact_od_measure_every'] == 1
    measure_pp = (r % config['bact_od_measure_every'] == 2) if use_pp else False
    return measure_ap, measure_pp, measure_lagoon

def check_no_double_measurements(num_rounds, config, use_pp): 
    for r in range(num_rounds):
        measure_ap_od, measure_pp_od, take_lum_sample = measurements_to_take(r, config, use_pp)
        if measure_ap_od + measure_pp_od + take_lum_sample > 1: 
            raise ValueError(f'Double-measurement detected in round {r}. Measurement flags: {measure_ap_od, measure_pp_od, take_lum_sample}')

def restore_state_from_run(run_dir: Path) -> int:
    with open(run_dir / 'rnd.txt', 'r') as f:
        start_round = int(f.read())
        return start_round + 1
    
def create_round_folder(run_dir: Path, round_num: int) -> Path:
    round_dir = run_dir / f'round{round_num:03d}'
    round_dir.mkdir(exist_ok=True)
    round_info = {'datetime': str(datetime.now())}
    with open(round_dir / 'info.json', 'w') as f:
        json.dump(round_info, f)

def pace_to_prance_dilution_rate(dilution_rate):
    """Convert a dilution rate in volumes/hour to a prace dilution rate."""
    return (1 - 1 / np.exp(dilution_rate))

def load_lagoon_config(path: Path) -> dict:
    """Reads a lagoon config; plate-reader experiment files are resolved relative to the repo root."""
    assert path.exists(), f'Path {path} does not exist.'
    with open(path, 'r') as f:
        config = json.load(f)
    config['measurements'] = [(name, str(Path(exp_path).resolve())) for name, exp_path in config['measurements']]
    return config


def run_protocol(ham_int: HamiltonInterface, pager: Pager, ispy_class, simulate, num_prance_rounds, run_dir, lagoon_config: dict, 
                 stringency: LagoonStringency, init_growth_time=0, use_pp=True, continue_from_run=False, bact_pregrow=False, 
                 min_bact_pregrow_rounds=0, run_bact_checks=False, run_lagoon_checks=False):
    assert use_pp == False or bact_pregrow == True, "when using PP, we have to pre-grow to get the initial OD."
    assert use_pp == True or np.all(np.array(lagoon_config['pp_concentration']) == 0.0), 'lagoon config uses PP, but use_pp flag is not set'
    check_no_double_measurements(num_prance_rounds, ap_config, use_pp)
    maybe_sleep = lambda dur: time.sleep(dur if not simulate else 2)

    ## Load labware

    lmgr = LayoutManager('protocols/deck_prance.lay')
    mtp_reader_plate = layout_item(lmgr, Plate96, 'MTP_Reader')
    sample_plate = layout_item(lmgr, Plate96, 'plate_sample')
    temp_plate = sample_plate # layout_item(lmgr, Plate96, 'plate_temp')
    ap_plate = layout_item(lmgr, Plate96, 'dwp_ap_incubator')
    pp_plate = layout_item(lmgr, Plate96, 'dwp_pp_incubator')
    inducer_plate = layout_item(lmgr, Plate96, 'dwp_induction')
    lagoon_plate = layout_item(lmgr, Plate96, 'dwp_lagoon')
    res_ara = layout_item(lmgr, Plate96, 'res_ara')
    res_medium = layout_item(lmgr, Plate96, 'res_medium')
    res_waste_lagoon = layout_item(lmgr, Plate96, 'res_waste_lagoon')
    res_waste_bact = layout_item(lmgr, Plate96, 'res_waste_bact')
    res_bleach = layout_item(lmgr, Plate96, 'res_bleach')
    res_water1 = layout_item(lmgr, Plate96, 'res_water1')
    ap_sample_tips = layout_item(lmgr, Tip96, 'tips_ap_incubator')
    pp_sample_tips = layout_item(lmgr, Tip96, 'tips_pp_incubator')
    induction_tips = layout_item(lmgr, Tip96, 'tips_induction')
    lagoon_tips = layout_item(lmgr, Tip96, 'tips_lagoon')
    backup_tips_1ml = layout_item(lmgr, Tip96, 'tips_backup')
    backup_tips_rack = TipRack([backup_tips_1ml], state_file='state/prance_tips.json')
    med_poss = res_medium[:, 0]
    waste_poss_lagoon = res_waste_lagoon[:, 0]
    waste_poss_bact = res_waste_bact[:, 0]
    medium_tips = pp_sample_tips[:, 11]
    ara_poss = res_ara[:, 0]
    bleach_poss = res_bleach[:, 0]
    water1_poss = res_water1[:, 0]
    
    if continue_from_run:
        start_round = restore_state_from_run(run_dir)
        print(f'Continuing from round {start_round}')
    else:
        start_round = 0

    rec_dir = run_dir / 'recordings'
    rec_dir.mkdir(exist_ok=True)
    logger = logging.getLogger('spcas9ps')


    ## Run protocol
    try:
        logger.info('Setting up the sytem')
        ham = Hamilton(ham_int, simulate=simulate)
        no_tip_handler = NoTipHandler(backup_tips_rack)
        insuffucient_liquid_handler = InsufficientLiquidHandler()
        ham.register_error_handler(oemerr.NoTipError, no_tip_handler)
        ham.register_error_handler(oemerr.InsufficientLiquidError, insuffucient_liquid_handler)
        ham.initialize()
        hhs_set_simulation(ham_int, 1 if simulate else 0)

        # Init liquid volume tracker 
        for plate in [res_medium, res_waste_lagoon, res_waste_bact, res_ara, inducer_plate, 
                      lagoon_plate, sample_plate, res_bleach, res_water1]:
            ham.liquid_tracker_init(plate, 0)
        ham.liquid_tracker_init(ap_plate, ap_config['incubator_well_volume'])
        if use_pp: 
            ham.liquid_tracker_init(pp_plate, pp_config['incubator_well_volume'])
        ham.liquid_tracker_init(lagoon_plate, lagoon_config['lagoon_well_volume'])
               
        ap_hhs = HeaterShaker(ham_int, hhs_pos=POS_AP_HHS, container=ap_plate)
        pp_hhs = HeaterShaker(ham_int, hhs_pos=POS_PP_HHS, container=pp_plate)
        inducer_hhs = HeaterShaker(ham_int, hhs_pos=POS_INDUCER_HHS, container=inducer_plate)
        lagoon_hhs = HeaterShaker(ham_int, hhs_pos=POS_LAGOON_HHS, container=lagoon_plate)
        lagoon_plate_storage = PlateStorage(ham_int, plate_stacks=LAGOON_PLATE_STACKS, free_stacks=LAGOON_FREE_STACKS, 
                                            plates_per_stack=8) 
        plate_storage = PlateStorage(ham_int, plate_stacks=BACT_PLATE_STACKS, free_stacks=BACT_FREE_STACKS, 
                                        plates_per_stack=8)
        plate_reader = PlateReader(ham_int, mtp_reader_plate, simulation=simulate)            
        ap_pipetter = IncubatorPipettor(ham, ap_hhs, med_poss, waste_poss_bact, ap_sample_tips, medium_tips, 
                                        ap_config, prefix='ap_')
        ap_growth_controller = GrowthRateController(init_growth_rate=ap_config['growth_factor'])
        ap_controller = IncubatorController(ham, ap_pipetter, ap_growth_controller, plate_storage, plate_reader,
                                            sample_plate=sample_plate, temp_plate=temp_plate, run_dir=run_dir, 
                                            config=ap_config, prefix='ap_') 
        pp_pipetter = IncubatorPipettor(ham, pp_hhs, med_poss, waste_poss_bact, pp_sample_tips, medium_tips, 
                                        config=pp_config, prefix='pp_')
        pp_growth_controller = GrowthRateController(init_growth_rate=pp_config['growth_factor'])
        pp_controller = IncubatorController(ham, pp_pipetter, pp_growth_controller, plate_storage, plate_reader,
                                            sample_plate=sample_plate, temp_plate=temp_plate, run_dir=run_dir, 
                                            config=pp_config, prefix='pp_')
        lagoon = Lagoon(
            ham, inducer_hhs, ap_hhs, pp_hhs, lagoon_hhs, sample_plate, temp_plate, med_poss, ara_poss, 
            waste_poss_lagoon, induction_tips, 
            ap_sample_tips, pp_sample_tips, lagoon_tips, lagoon_plate_storage, plate_reader, lagoon_config, run_dir)
        lagoon_controller = LagoonController(lagoon, stringency, lagoon_config)
    
        washer = WashStation(ham, water_res1=water1_poss, water_res2=None, sds_res=bleach_poss)
        
        # Start heater-shakers
        ap_hhs.set_temp(ap_config['hhs_temp'])
        ap_hhs.start_shaking(ap_config['hhs_rpm'])
        if use_pp:
            pp_hhs.set_temp(pp_config['hhs_temp'])
            pp_hhs.start_shaking(pp_config['hhs_rpm'])
        lagoon_hhs.set_temp(lagoon_config['hhs_temp'])
        lagoon_hhs.start_shaking(lagoon_config['hhs_rpm'])
        inducer_hhs.set_temp(lagoon_config['hhs_temp'])
        inducer_hhs.start_shaking(lagoon_config['induction_rpm'])

    except HamiltonError as err:
        logger.exception('Exception occurred, aborting the run')
        pager.send_error('Exception ocurred, aborting the run')
        return err
   
    t = Timer()
    t.start()
    try: 
        ispy = ispy_class(output_file=rec_dir / f'recording_prep.mp4', 
                            log_file=rec_dir / f'ispy_prep.log')
        ispy.start()
        # tightness_check(ham_int)
        if run_bact_checks:
            ap_controller.check()
        if run_lagoon_checks:
            lagoon_plate_storage.check()
            for _, exp_path in lagoon_config['measurements']:
                plate_reader.read_plate(exp_path)
        ispy.stop()
    except HamiltonError as err:
        logger.exception('Exception occurred, aborting the run')
        pager.send_error('Exception occurred, aborting the run')
        ispy.stop()
        return err

    t.stop()
    elapsed_time_sec = t.elapsed_time_sec()
    init_growth_time_adjusted = max(init_growth_time*60 - elapsed_time_sec, 0)
    next_run = ham_utils.future_date(init_growth_time_adjusted)
    logger.info(f'Pre-growing without dilution, next run at {next_run.strftime("%Y.%m.%d %H:%M:%S")}')
    
    maybe_sleep(init_growth_time_adjusted)     

    num_pre_growth_rounds = 0
    continue_pre_growth = bact_pregrow or num_pre_growth_rounds < min_bact_pregrow_rounds
    while continue_pre_growth:
        logger.info(f'Starting pre-growth round {num_pre_growth_rounds}')
            
        ispy = ispy_class(output_file=rec_dir / f'recording_round{num_pre_growth_rounds:03d}.mp4', 
                            log_file=rec_dir / f'ispy_round{num_pre_growth_rounds:03d}.log')
        t = Timer()
        create_round_folder(run_dir, num_pre_growth_rounds)
        ispy.start()
        t.start()
        try: 
            initialize(ham_int)
            if num_pre_growth_rounds % 4 == 3 and not simulate: # tightness check doesn't work in simulation mode.
                tightness_check(ham_int)
            if use_pp:
                pp_od = pp_controller.maintain_od(measure_od=True)
                median_pp_od = np.percentile(pp_od, BACT_OD_PERCENTILE)
                pp_ready = median_pp_od >= pp_config['target_od']
                pp_ready = pp_ready or not bact_pregrow # if we're not pre-growing to equalize the plate, we don't care about od.
                pp_log_string = f'PP median={median_pp_od:0.2f}, target = {pp_config["target_od"]}'
            else:
                pp_ready = True
                pp_log_string = 'PP is not used.'

            ap_od = ap_controller.maintain_od(measure_od=True)
            median_ap_od = np.percentile(ap_od, BACT_OD_PERCENTILE)
            ap_ready = median_ap_od >= ap_config['target_od']
            ap_ready = ap_ready or not bact_pregrow # if we're not pre-growing to equalize the plate, we don't care about od.
            continue_pre_growth = (not ap_ready or not pp_ready)
            if num_pre_growth_rounds < min_bact_pregrow_rounds: 
                continue_pre_growth = True
            logger.info(f'continue pre-growth: {continue_pre_growth}.\n'
                        f'AP median={median_ap_od:0.2f}, target = {ap_config["target_od"]}\n'
                        f'{pp_log_string}')
        except Exception as err: 
            logger.exception('Exception occurred, aborting the run')
            pager.send_error('Exception occurred, aborting the run')
            ispy.stop()
            return err

        t.stop()
        elapsed_time_sec = t.elapsed_time_sec()
        remaining_time_min = ap_config['dilution_interval_mins'] - elapsed_time_sec // 60
        next_run = ham_utils.future_date(remaining_time_min*60)
        logger.info(f'Elapsed time: {ham_utils.seconds_to_hms(elapsed_time_sec)}, sleeping for {remaining_time_min} minutes')
        logger.info(f'next run at {next_run.strftime("%Y.%m.%d %H:%M:%S")}')
        
        ispy.stop()
        try:   
            maybe_sleep(remaining_time_min*60)   
        except KeyboardInterrupt:
            logger.info('Aborting the run')
            break
        num_pre_growth_rounds += 1

    lagoon._round = num_pre_growth_rounds # TODO: this is very ugly.

    logger.info('Starint PRANCE')
    for r in range(num_pre_growth_rounds, num_pre_growth_rounds + num_prance_rounds):            
        logger.info(f'Starting PRANCE round {r}')
            
        ispy = ispy_class(output_file=rec_dir / f'recording_round{r:03d}.mp4', 
                            log_file=rec_dir / f'ispy_round{r:03d}.log')
        t = Timer()
        create_round_folder(run_dir, r)
        
        ispy.start()
        t.start()

        try: 
            initialize(ham_int)
            if r % 4 == 3 and not simulate: # tightness check doesn't work in simulation mode.
                tightness_check(ham_int)
            
            stringency.set_round(r-num_pre_growth_rounds)
            logger.info('Current dillution rate:\n'+stringency.dilution_rate().to_string())
            
            measure_ap_od, measure_pp_od, take_lum_sample = measurements_to_take(r-num_pre_growth_rounds, ap_config, use_pp)            
            
            lagoon_controller.induce(take_sample=take_lum_sample)

            timer_induction = Timer()
            timer_induction.start()
            
            ap_controller.maintain_od(measure_od=measure_ap_od)
            if use_pp: 
                pp_controller.maintain_od(measure_od=measure_pp_od)
            timer_induction.stop()

            logger.info(f'AP/PP maintanance took {ham_utils.seconds_to_hms(timer_induction.elapsed_time_sec())}')
            sleep_time = max(0, lagoon_config['induction_time_mins'] * 60 - timer_induction.elapsed_time_sec())
            maybe_sleep(sleep_time)
            
            lagoon_controller.sample_and_dilute(take_sample=take_lum_sample)
            washer.wash_1ml(induction_tips, n_cols=lagoon_config['num_cols'])
            
        except Exception as err: 
            logger.exception('Exception occurred, aborting the run')
            pager.send_error('Exception occurred, aborting the run')
            ispy.stop()
            return err

        t.stop()
        elapsed_time_sec = t.elapsed_time_sec()
        remaining_time_min = max(0, ap_config['dilution_interval_mins'] - elapsed_time_sec // 60)
        next_run = ham_utils.future_date(remaining_time_min*60)
        logger.info(f'Elapsed time: {ham_utils.seconds_to_hms(elapsed_time_sec)}, sleeping for {remaining_time_min} minutes')
        logger.info(f'next run at {next_run.strftime("%Y.%m.%d %H:%M:%S")}')
        
        ispy.stop()
        with open(run_dir / 'rnd.txt', 'w') as f:
            f.write(str(r))
        try:   
            maybe_sleep(remaining_time_min*60)   
        except KeyboardInterrupt:
            logger.info('Aborting the run')
            break
    return None
         
    
def main(make_stringency):
    """Runs PRANCE from the command line; make_stringency builds the dilution schedule from the lagoon config."""
    load_dotenv()
    pager = pager_from_env()

    # create the top-level parser
    parser = argparse.ArgumentParser()

    # add the arguments
    parser.add_argument("--simulate", action='store_true',
                        help="Boolean flag to simulate. If provided, simulation will be enabled.")

    parser.add_argument("--num_rounds", type=int, required=True,
                        help="The number of rounds for the simulation. This is a required argument.")

    parser.add_argument("--bact_pre_grow", action='store_true', 
                        help="If true, will pre-grow AP (and PP) bacteria until certain median well reaches target OD")
    parser.add_argument("--min_bact_pregrow_rounds", type=int, default=0,
                        help="Minimum number of rounds to pre-grow bacteria before starting PRANCE. "
                        "Only applied if bact_pre_grow is set.")
    parser.add_argument("--init_growth_time", type=int, required=False, default=0,
                        help="Pre-growth without dilution time in minutes (0 by default).")

    parser.add_argument("--run_bact_checks", action='store_true',
                        help="If true, fill run checks to make sure plate handling and other error-prone parts of bacterial culture are working.")
    
    parser.add_argument("--run_lagoon_checks", action='store_true',
                        help="If true, fill run checks to make sure plate handling and other error-prone parts of lagoon maintanance are working.")
    
    parser.add_argument("--continue_from_run", type=str, default=None, help="If provided, eperiment state will be restored "
                        "from the provided directory and the protocol will continue the experiment from where it finished.")
    
    parser.add_argument("--lagoon_config", type=str, help="Path to the lagoon config file.",
                        default='run_config/lagoon_config.json')
    
    parser.add_argument('--use_pp', action='store_true', help='If true, use PP incubator as well.')
    parser.add_argument('--reset_backup_tips', action='store_true', help='If true, reset the backup tips state file.')

    # parse the command line arguments
    args = parser.parse_args()
    continue_from_run = args.continue_from_run is not None
    run_dir = Path(args.continue_from_run) if args.continue_from_run is not None else None
    run_dir = configure_logging(testing=False, run_dir=run_dir)
    
    if args.reset_backup_tips:
        with open('state/prance_tips.json', 'w') as f:
            json.dump({'curr_rack': 0, 'curr_pos': 0}, f)

    lagoon_config = load_lagoon_config(Path(args.lagoon_config))
    stringency = make_stringency(lagoon_config)

    # simulate=True opens Venus Run Control in the foreground; the operator starts the run there.
    with HamiltonInterface(simulate=True) as ham_int: 
        run_protocol(ham_int, pager, SpyRecorder, args.simulate, args.num_rounds, run_dir, lagoon_config, stringency,
                     args.init_growth_time, use_pp=args.use_pp, continue_from_run=continue_from_run, 
                     bact_pregrow=args.bact_pre_grow, min_bact_pregrow_rounds=args.min_bact_pregrow_rounds,
                     run_bact_checks=args.run_bact_checks, run_lagoon_checks=args.run_lagoon_checks)


if __name__ == '__main__':
    main(StaticStringency)
