"""8-row plate frames: rows A-H, columns numbered from 1."""
import pandas as pd

def set_plate_axes(df: pd.DataFrame) -> pd.DataFrame:
    """ Given a dataframe representing a multiwell plate, set axes to be proper plate axes. """
    
    df.columns = range(1, len(df.columns)+1)
    df.index = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H'][:len(df.index)]
    return df 

def create_plate(values) -> pd.DataFrame:
    """ Creates a properly labelled multiwell plate from raw values. """
    df = pd.DataFrame(values)
    return set_plate_axes(df)
