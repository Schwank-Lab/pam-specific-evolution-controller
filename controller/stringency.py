"""Feedback control of selection stringency from qPCR titers (Supplementary Text 2).

Titers are qPCR Ct values (lower Ct = more phage). Dilution rates here are dilution factors D
per round, vol_after = vol_before / D, so ln(D) is the number of lagoon volumes exchanged per round.
"""
from typing import Union

import numpy as np
import pandas as pd

def calculate_dilution_rate(gr, ct_init, ct_target, K):
    """
    Calculates dilution rate that will reach target Ct in K dilution rounds, starting from ct_init Ct
    """
    # First, calculate the difference between target and effective ct if we don't dilute at all
    target_ct_diff_log2 = -(ct_init-ct_target) + gr*K/np.log(2)
    # Second, calcuate dilution rate that will close this difference
    target_D_log2 = target_ct_diff_log2 / K
    target_D = np.power(2, target_D_log2)
    return target_D

def adjust_pp_fraction_and_dr(D_target, pp_frac_prev, ct_final, pp_frac_delta=0.2, d_min = 0.5, d_max=2.5, 
                              ct_saturation=13):
    """
    Adjust dilution rate and pp_fraction. 

    params: 
        - D_target: target dilution rate that we want to maintain. 
                    If this dilution rate falls out of range, we'll adjust PP fraction instead.
        - ct_saturation:  cts < high_ct are entrepreted as phage being at saturation. 
                    In that case, we will increase PP fraction independently of target dilution rate. 
    """
    d_target = np.log(D_target)
    # If target dilution rate is too low, decraese PP fraction instead
    pp_frac_dec = np.maximum(pp_frac_prev - pp_frac_delta, 0.0)
    idx_frac_dec = np.logical_or(d_target < d_min, np.isnan(d_target))
    pp_frac_new = np.where(idx_frac_dec, pp_frac_dec, pp_frac_prev)
    d_new = np.where(idx_frac_dec, d_min, d_target)

    # If target dilution rate is too high, increase PP fraction instead
    pp_frac_inc = np.minimum(pp_frac_prev + pp_frac_delta, 1.0) 
    idx_frac_inc = np.logical_or(d_target > d_max, ct_final < ct_saturation)
    pp_frac_new = np.where(idx_frac_inc, pp_frac_inc, pp_frac_new)
    d_new = np.where(np.logical_and(idx_frac_inc, pp_frac_new != pp_frac_prev), 
                     d_min, d_new) # reset dilution rate when increasing PP fraction
    d_new = np.where(np.logical_and(idx_frac_inc, pp_frac_new == pp_frac_prev),
                     d_max, d_new) # max out dilution rate when we can't incrase PP fraction anymore.
    
    return np.exp(d_new), pp_frac_new

def predict_ct(ct_init, gr, D, K):
    """ Predict Ct value after K rounds of D dilution, assuming constant growth rate of gr."""
    ct_diff_ln = gr*K - K*np.log(D)
    ct_diff_log2 = ct_diff_ln / np.log(2)
    ct_final = ct_init - ct_diff_log2
    return ct_final

def calculate_total_dilution(D: Union[float, np.array, pd.Series, pd.DataFrame], K: Union[float, np.array, pd.Series, pd.DataFrame]) -> Union[float, np.array, pd.Series, pd.DataFrame]:
    """ 
    Calculate total dilution factor after K rounds of dilution.

    D are dilution rates, in the form vol_after_dilution = vol_before_dilution / D

    D: 2D,1D tensor or a constant of dilution rates per well
    K: number of dilution rounds (has to be the same shape as D)
    """
    # TODO: modify to check that D and K are actually compatible.
    return np.log(D) * K

def estimate_phage_propagation(ct_init, ct_final: pd.DataFrame, total_dilution, num_rounds, low_th=30):
    """
    Estimates phage propagation rate between two qPCR measurements.
    ct_init: initial phage titer, qPCR Ct value
    ct_final: final phage titer, qPCR Ct values
    dr_history: dilution rates, 3D tensor with shape (num_rounds, num_rows, num_columns)
    low_th: for Ct values above this threshold we'll assume that phage could not be detected and thus growth rate can't be inferred. 
    """
    ct_diff_log2 = -(ct_final - ct_init)
    ct_diff_ln = ct_diff_log2 * np.log(2)
    
    g_r = (ct_diff_ln + total_dilution) / num_rounds
    g_r = g_r.where((ct_final < low_th) & (ct_init < low_th), np.nan)
    
    return g_r
