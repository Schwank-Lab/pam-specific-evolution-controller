"""Heater-shaker control outside a run, e.g. `python -m protocols.hhs_ctl stop all` to stop shakers left running."""

import os
from pyhamilton import (HamiltonInterface,  LayoutManager, 
 Plate96, Tip96, initialize, tip_pick_up, tip_eject, 
 aspirate, dispense,  oemerr, resource_list_with_prefix, normal_logging,
 layout_item)
import time 

# Heater-Shaker Commands
from pyhamilton import(hhs_begin_monitoring, hhs_create_star_device, hhs_create_usb_device,
            hhs_end_monitoring, hhs_get_firmware_version, hhs_get_serial_num, hhs_get_shaker_param,
            hhs_get_shaker_speed, hhs_get_temp_param, hhs_get_temp, hhs_get_temp_state, hhs_send_firmware_cmd,
            hhs_set_plate_lock, hhs_stop_all_shakers, hhs_set_shaker_param, 
            hhs_set_simulation, hhs_set_temp_param, hhs_set_usb_trace, hhs_start_all_shaker,
            hhs_start_all_shaker_timed, hhs_start_shaker, hhs_start_shaker_timed, hhs_start_temp_ctrl,
            hhs_stop_shaker, hhs_stop_temp_ctrl, hhs_terminate, hhs_wait_for_shaker, hhs_wait_for_temp_ctrl,
            SHAKER_DIRECTION_CLOCKWISE, SHAKER_DIRECTION_COUNTERCLOCKWISE)


lmgr = LayoutManager('protocols/deck_prance.lay')

simulation = 0

import sys
import argparse

def main(start_stop, node_ids, rpm, temp):
    with HamiltonInterface(simulate=True) as ham_int: 
        normal_logging(ham_int, os.getcwd()) # write to the `log` directory in the current folder
        initialize(ham_int)
        
        nodes = list(range(1,5)) if node_ids == ['all'] else list(map(int, node_ids))

        print('Using nodes:', nodes)
        hhs = [hhs_create_usb_device(ham_int, used_node=node) for node in nodes]
        for node, hh in zip(nodes, hhs):
            rotation_direction = SHAKER_DIRECTION_CLOCKWISE if node % 2 == 0 else SHAKER_DIRECTION_COUNTERCLOCKWISE 
            hhs_set_shaker_param(ham_int, hh, shaking_direction=rotation_direction)
        
        try: 
            hhs_set_simulation(ham_int, simulation)
            if start_stop == 'start':
                for shaker in hhs:
                    hhs_start_temp_ctrl(ham_int, shaker, temp, wait_for_temp_reached=0)   
                hhs_start_all_shaker(ham_int, rpm) 
            elif start_stop == 'stop':
                hhs_stop_all_shakers(ham_int)
                for shaker in hhs:
                    hhs_stop_temp_ctrl(ham_int, shaker)
               
        finally:
            hhs_terminate(ham_int)

if __name__ == '__main__': 
    parser = argparse.ArgumentParser(description='Control HamiltonInterface with command line parameters.')
    parser.add_argument('start_stop', type=str, help='either "start" or "stop"')
    parser.add_argument('node_ids', type=str, nargs='+', help='user_node ids or "all"')
    parser.add_argument('--rpm', type=int, default=750, help='rpm')
    parser.add_argument('--temp', type=int, default=45, help='temp')
    args = parser.parse_args()
    main(args.start_stop, args.node_ids, args.rpm, args.temp)
