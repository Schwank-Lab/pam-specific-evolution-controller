import logging 
logger = logging.getLogger('spcas9ps')
from collections import deque


from pyhamilton import HamiltonInterface, Plate96

from pyhamilton import (move_plate, get_plate_gripper_seq, place_plate_gripper_seq, move_plate_gripper_seq)

GRIP_WIDTH_CLOSED = 81
GRIP_WIDTH_OPEN = 87
GRIP_HEIGHT = 4
GRIP_FORCE = 7
GRIP_TOOL_CHANNEL = 8 # Will use channel 3, 4. Numbering starts at the back of the deck.


class PlateStorage:
    
    TRANSPORT_TOOL = 'COREGripTool_OnWaste_1000ul_0001'

    # TODO: create from layout
    # TODO: store state between sessions

    def __init__(self, ham: HamiltonInterface, plate_stacks, free_stacks, plates_per_stack=9):
        # TODO: udpate to use multiple stacks
        self._ham = ham
        self._plate_stack = deque(plate_stacks)
        self._pos = plates_per_stack  # counting from the top of the rack
        self._free_stack = deque(free_stacks)
        self._free_pos = 1
        self._plate_per_stack = plates_per_stack    

    def get_plate(self, pos_to, storage_plate=None, check_plate=0):
        if storage_plate is None: 
            storage_plate = self._next_plate_pos()
        get_plate_gripper_seq(self._ham, storage_plate, self.TRANSPORT_TOOL, 
                              gripHeight=GRIP_HEIGHT, gripWidth=GRIP_WIDTH_CLOSED, widthBefore=GRIP_WIDTH_OPEN, 
                              gripForce=GRIP_FORCE,
                              checkPlate=check_plate, gripperToolChannel=GRIP_TOOL_CHANNEL)
        if not isinstance(pos_to, str): 
            pos_to = pos_to.layout_name()
        place_plate_gripper_seq(self._ham, pos_to, self.TRANSPORT_TOOL) 
    
    def pos_to_plate(self, stack, pos):
        return f'Cos_96_Vb_{stack:04}_{pos:04}'
    
    def curr_plate_pos(self): 
        return self.pos_to_plate(self._plate_stack[0], self._pos)
    
    def _next_plate_pos(self):
        assert len(self._plate_stack) > 0 # TODO: this should be an exception
        plate = self.curr_plate_pos()
        self._pos -= 1
        if self._pos < 1: 
            free_stack = self._plate_stack.popleft()
            self._free_stack.append(free_stack)
            self._pos = self._plate_per_stack
        return plate  

            
    def store_plate(self, pos_from, storage_pos=None, check_plate=0):
        # Note: the code below uses '#layout_name()' method, which assumes that there's a 
        # sequence on the deck that matches the layout name of the labware
        if not isinstance(pos_from, str):
            pos_from = pos_from.layout_name() 
        get_plate_gripper_seq(self._ham, pos_from, self.TRANSPORT_TOOL, 
                              gripHeight=5, gripWidth=GRIP_WIDTH_CLOSED, widthBefore=GRIP_WIDTH_OPEN, 
                              gripForce=GRIP_FORCE,
                              checkPlate=check_plate, gripperToolChannel=GRIP_TOOL_CHANNEL)
        if storage_pos is None:
            storage_pos = self._next_free_pos()
        place_plate_gripper_seq(self._ham, storage_pos, self.TRANSPORT_TOOL)
        logger.debug(f'Saving plate to {storage_pos}')
        return storage_pos  


    def curr_free_pos(self):
        return self.pos_to_plate(self._free_stack[0], self._free_pos)
    
    def _next_free_pos(self): 
        """ returns current free position in the storage, increments that position. """
        assert len(self._free_stack) > 0 # TODO: this should be an exception
        free_plate = self.curr_free_pos()
        self._free_pos += 1
        if self._free_pos > self._plate_per_stack:
            self._free_stack.popleft()
            self._free_pos = 1
        return free_plate
    
    def check(self):
        assert self._free_pos == 1, 'Check can be executed only before plate are moved.'
        assert self._pos == self._plate_per_stack 
        free_plate = self.pos_to_plate(self._free_stack[0], self._free_pos)
        for stack in self._plate_stack:
            test_plate = self.pos_to_plate(stack, self._plate_per_stack)
            self.get_plate(pos_to=free_plate, storage_plate=test_plate, check_plate=1)
            self.store_plate(pos_from=free_plate, storage_pos=test_plate)
        
def test_plate_storage():
    plate_storage = PlateStorage(ham=None, plate_stacks=[2, 3], free_stacks=[4], plates_per_stack=3)

    taken_plates = [plate_storage._next_plate_pos() for _ in range(5)]
    assert taken_plates == ['Cos_96_Vb_0002_0003', 'Cos_96_Vb_0002_0002', 'Cos_96_Vb_0002_0001',
                            'Cos_96_Vb_0003_0003', 'Cos_96_Vb_0003_0002'], taken_plates
    
    free_pos = [plate_storage._next_free_pos() for _ in range(5)]
    assert free_pos == ['Cos_96_Vb_0004_0001', 'Cos_96_Vb_0004_0002', 'Cos_96_Vb_0004_0003', 
                        'Cos_96_Vb_0002_0001', 'Cos_96_Vb_0002_0002'], free_pos

test_plate_storage()
       