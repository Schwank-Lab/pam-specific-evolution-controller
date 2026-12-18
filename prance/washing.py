import logging

import prance.pipetting as pipetting 
from .hamilton import Hamilton

logger = logging.getLogger('spcas9ps')
liq_class_wash_1ml = 'spcas9ps_wash_1ml '

class WashStation:

    def __init__(self, ham: Hamilton, water_res1: list, water_res2: list, sds_res: list):
        self._ham = ham
        self._water_res1 = water_res1
        self._water_res2 = water_res2
        self._sds_res = sds_res
        if water_res1 is None:
            assert water_res2 is None
            print('WashStation: water_res1 and water_res2 are not specified, tips will not be rinsed')
        elif water_res2 is None:
            print('WashStation: water_res2 is not specified, tips will only be rinsed once')


    def wash_1ml(self, tips, n_cols = None, wash_vol = 100, pick_up_tips=True):
        self.wash(tips, n_cols, liq_class_wash_1ml, wash_vol, pick_up_tips)

    def wash(self, tips, n_cols: int, liq_class, vol, pick_up_tips):
        if n_cols is None:
            assert type(tips) is list
            self.wash_tips(tips, liq_class, vol, pick_up_tips)
            return 
        for col in range(n_cols):
            self.wash_tips(tips[:, col], liq_class, vol, pick_up_tips)    
    
    def wash_tips(self, tips, liq_class, vol, liq_height=2, mix_cycles=3, pick_up_tips=True):
        if pick_up_tips:
            self._ham.tip_pick_up(tips)
        # wash with bleach   
        self._ham.aspirate(self._sds_res, [vol]*8, liquidClass = liq_class, 
                           mixCycles=mix_cycles, mixVolume=vol, liquidHeight=liq_height,
                           airTransportRetractDist=pipetting.AIR_DISPENCE_HEIGHT_DWP)
        self._ham.dispense(self._sds_res, [vol]*8, liquidClass = liq_class, 
             liquidHeight=liq_height)
        # first rinse 
        if self._water_res1 is not None:
            self._ham.aspirate(self._water_res1, [vol*2]*8, liquidClass = liq_class,
                            mixCycles=mix_cycles, mixVolume=vol, liquidHeight=liq_height,
                            airTransportRetractDist=pipetting.AIR_DISPENCE_HEIGHT_DWP)
            self._ham.dispense(self._water_res1, [vol*2]*8, liquidClass = liq_class, 
                liquidHeight=liq_height)
        # second rinse
        if self._water_res2 is not None:
            self._ham.aspirate(self._water_res2, [vol*2]*8, liquidClass = liq_class, 
                            mixCycles=mix_cycles, mixVolume=vol, liquidHeight=liq_height,
                            airTransportRetractDist=pipetting.AIR_DISPENCE_HEIGHT_DWP)
            self._ham.dispense(self._water_res2, [vol*2]*8, liquidClass = liq_class, 
                liquidHeight=liq_height)
        if pick_up_tips:
            self._ham.tip_eject(tips)
