import numpy as np

from pyhamilton import (HamiltonInterface,  LayoutManager, 
 Plate96, Plate384, Tip96, initialize, tip_pick_up, tip_eject, 
 aspirate, dispense,  oemerr, resource_list_with_prefix, normal_logging,
 layout_item)
import pandas as pd

import prance.ham_utils as ham_utils 
from .hamilton import Hamilton

import logging 
logger = logging.getLogger('spcas9ps')

AIR_DISPENCE_HEIGHT_DWP = 40   
AIR_DISPENCE_HEIGHT_WASTE = 40
AIR_DISPENSE_SAMPLE = 10
PRESSURE_LLD_FROM_LIQUID_CLASS = 5
CAPACITANCE_LLD = 3

liq_class_1ml = 'HighVolumeFilter_Water_DispenseJet_Empty'
liq_class_1ml_partial = 'HighVolumeFilter_Water_DispenseJet_Part'
liq_class_1ml_surface = 'HighVolumeFilter_Water_DispenseSurface_Empty'
liq_class_10ul = 'LowVolume_Water_DispenseSurface_Empty' # liquid class for sample
liq_class_300ml = 'StandardVolume_Water_DispenseJet_Empty'
liq_class_1ml_waste = 'spcas9ps_waste'
liq_class_1ml_medium = 'spcas9ps_medium'
liq_class_1ml_sample = 'spcas9ps_sample'
liq_class_1ml_induce = 'spcas9ps_induce_inc'
liq_class_300ul_induce = 'spcas9ps_induce_ara'


def check_measured_lv(ham: Hamilton, measured_lv, plate: Plate96, tol=50) -> bool:
    if not ham.liquid_tracker_enabled():
        logger.debug('check_measure_lv: liquid tracker not enabled, skipping check.')
        return True
    is_ok = True
    for col in range(len(measured_lv.columns)):
        expected_lv = ham.liquid_tracker_get_lv(plate[:, col])
        if not np.allclose(measured_lv.iloc[:, col], expected_lv, atol=tol):
            logger.warning(f'check_measured_lv: measured lv {measured_lv.iloc[:, col]} does not match expected lv {expected_lv} for column {col} of plate {plate}.')
            is_ok = False
    return is_ok

def pipette_sample(ham: Hamilton, src_plate: Plate96, dest_plate: Plate96, 
                tips: Tip96, vol, num_cols, liq_class, use_lld=False, liquid_height=AIR_DISPENSE_SAMPLE): 
    """ Pipettes fixed volume from source to destination plate. 
        if use_lld is True, then capacitanceLLD is used to detect liquid volume and returned as a result.
    """
    vols = ham_utils.create_constant_plate(vol, num_cols)
    return pipette_plate_to_plate(ham, src_plate, dest_plate, tips, vols, liq_class, use_lld, liquid_height)
    

def pipette_plate_to_plate(ham: Hamilton, src_plate: Plate96, dest_plate: Plate96, tips: Tip96, vols: pd.DataFrame, 
                           liq_class, use_lld=False, liquid_height=AIR_DISPENSE_SAMPLE):
    logger.debug(f'Pipette {src_plate} to {dest_plate} (use_lld={use_lld}). Vols:')
    logger.debug(vols)
    num_cols = len(vols.columns)
    measured_lh = np.zeros(shape=(8, num_cols))
    follow_liquid = 1 if use_lld else 0
    for col in range(num_cols):
        vol = vols.iloc[:, col]
        ham.tip_pick_up(tips[:, col])
        result = ham.aspirate(src_plate[:, col], vol, 
                liquidClass = liq_class,
                capacitiveLLD = CAPACITANCE_LLD if use_lld else 0,
                liquidFollowing = follow_liquid,
                airTransportRetractDist = AIR_DISPENCE_HEIGHT_DWP)
        measured_lh[:, col] = result
        ham.dispense(dest_plate[:, col], vol, liquidHeight=liquid_height, 
                 liquidClass = liq_class)
        ham.tip_eject(tips[:, col])
    if use_lld:
        measured_lv = ham_utils.create_plate(measured_lh)
        # LLD returns liquid volume *before* aspiration, so we need to substract the volume that has been aspirated.
        measured_lv -= vols
        check_measured_lv(ham, measured_lv, src_plate)
        return measured_lv
    else: 
        return None  


def remove_media(ham: Hamilton, plate:Plate96, waste_pos:list, tips: Tip96, 
                 vols, num_cols, liq_class):
    logger.debug('remove_media')
    logger.debug(vols)
    for col in range(num_cols):
        vol = vols.iloc[:, col]
        ham.tip_pick_up(tips[:, col])
        ham.aspirate(plate[:, col], vol, liquidClass = liq_class, 
                     airTransportRetractDist=AIR_DISPENCE_HEIGHT_DWP)
        ham.dispense(waste_pos, vol, liquidClass = liq_class, 
                 liquidHeight=AIR_DISPENCE_HEIGHT_WASTE)
        ham.tip_eject(tips[:, col])


def add_media(ham: Hamilton, medium_volume, plate:Plate96, medium_pos:list, 
              medium_tips: Tip96, num_cols, liq_class_med, dispense_height=AIR_DISPENCE_HEIGHT_DWP):
    """ Fill a plate from medium reservoire."""
    logger.debug('add_media')
    logger.debug(medium_volume)
    ham.tip_pick_up(medium_tips)
    for col in range(num_cols):
        vol = medium_volume.iloc[:, col]
        ham.aspirate(medium_pos, vol, liquidClass = liq_class_med, 
                     airTransportRetractDist=AIR_DISPENCE_HEIGHT_WASTE)
        ham.dispense(plate[:, col], vol, liquidClass = liq_class_med, 
                 liquidHeight=dispense_height)
    ham.tip_eject(medium_tips)


def pipette_dilution(ham: Hamilton, plate: Plate96, current_volume, 
                     target_bact_volume, target_total_volume, medium_pos, waste_pos, 
                     medium_tips: list, plate_tips: Tip96, num_cols, liq_class_waste, liq_class_med):
    take_out_volume = current_volume - target_bact_volume
    assert np.all(take_out_volume <= current_volume)
    assert np.all(take_out_volume >= 0)
    medium_volume = target_total_volume - target_bact_volume
    assert np.all(medium_volume >= 0)
    remove_media(ham, plate, waste_pos, plate_tips, take_out_volume, num_cols, liq_class_waste)    
    add_media(ham, medium_volume, plate, medium_pos, medium_tips, num_cols, liq_class_med)
   

def measure_lv(ham: Hamilton, plate: Plate96, tips: Tip96, num_cols, liquid_class):
    measured_lh = np.zeros(shape=(8, num_cols))
    for col in range(num_cols):
        ham.tip_pick_up(tips[:, col])
        result = ham.aspirate(plate[:, col], [0]*8, capacitiveLLD = CAPACITANCE_LLD, 
                 liquidClass=liquid_class)
        measured_lh[:, col] = result
        ham.tip_eject(tips[:, col])
    return ham_utils.create_plate(measured_lh)