import numpy as np
import pandas as pd


def interpolate_wholer_curve(cycles_vec, stress_vec, discontinuity_point):
    """
    Interpolate the Wöhler curve data to create a continuous function.

    Parameters:
    cycles_vec (array-like): Array of cycle counts.
    stress_vec (array-like): Array of corresponding stress levels.
    discontinuity_point (float): Cycle count at which the curve changes slope.

    Returns:
    x_fitted (np.ndarray): Fitted cycle counts.
    y_fitted (np.ndarray): Fitted stress levels.
    m1, m2 (float): Slopes of the two linear segments in log-log space.
    b1, b2 (float): Intercepts of the two linear segments in log-log space.
    """

    # Interpolate missing values in log10 scale for x
    x_numeric = [float(val) if val != '' else np.nan for val in cycles_vec]
    x_log = np.array([np.log10(val) if not np.isnan(val) else np.nan for val in x_numeric])

    # Perform linear interpolation in log10 space
    x_interp_log = pd.Series(x_log).interpolate(method='linear').tolist()
    x_interp = np.array([float(10**float(val)) if not np.isnan(val) else float('nan') for val in x_interp_log])


    lin_band = float(discontinuity_point)
    n_point = int(1e7)
    x_vec1 = np.logspace(np.log10(1e0), np.log10(lin_band), n_point)
    x_vec2 = np.logspace(np.log10(lin_band), np.log10(1e10), n_point)

    idx_end = np.where(x_interp > lin_band)[0][0]

    log_x1 = np.log10(x_interp[:idx_end])
    log_y1 = np.log10(stress_vec[:idx_end])
    log_x2 = np.log10(x_interp[idx_end:])
    log_y2 = np.log10(stress_vec[idx_end:])

    m1,b1 = np.polyfit(log_x1, log_y1, 1)
    m2,b2 = np.polyfit(log_x2, log_y2, 1)

    y1 = x_vec1**m1 * 10**b1

    b2 = np.log10(10**b1*lin_band**(m1 - m2)) 
    y2 = x_vec2**m2 * 10**b2
    x_fitted = np.concatenate((x_vec1, x_vec2))
    y_fitted = np.concatenate((y1, y2))

    return x_fitted,y_fitted, m1, m2, b1, b2

def cycle_count_at_stress_level(m1,m2,b1,b2,lin_band,specific_stress):

    """
    Calculate the cycle count at a specific stress level.
    Use the output of the interpolate_wholer_curve function to get m1, m2, b1, b2, lin_band.
    
    Args:
        m1 (float): Slope of the first segment of the curve.
        m2 (float): Slope of the second segment of the curve.
        b1 (float): Intercept of the first segment of the curve.
        b2 (float): Intercept of the second segment of the curve.
        lin_band (float): The point where the curve changes slope.
        specific_stress (float): Specific stress value to return the cycle_count for.
    
    Returns:
        float: Cycle count at the specific stress level.
    """
    stress_at_discontinuity = 10**b1 * lin_band**m1 # Calculate the stress at the discontinuity point
    if specific_stress > stress_at_discontinuity:
        cycle_count = (specific_stress/(10**b1))**(1/m1)
    else:
        cycle_count = (specific_stress/(10**b2))**(1/m2)
    return cycle_count

def stress_at_cycle_count(m1,m2,b1,b2,lin_band,specific_cycle_count):
    """
    Calculate the stress level at a specific cycle count.
    Use the output of the interpolate_wholer_curve function to get m1, m2, b1, b2, lin_band.

    Args:
        m1 (float): Slope of the first segment of the curve.
        m2 (float): Slope of the second segment of the curve.
        b1 (float): Intercept of the first segment of the curve.
        b2 (float): Intercept of the second segment of the curve.
        lin_band (float): The point where the curve changes slope.
        specific_cycle_count (float): Specific cycle count to return the stress level for.

    Returns:
        float: Stress level at the specific cycle count.
    """
    if specific_cycle_count < lin_band:
        stress_level = 10**b1 * specific_cycle_count**m1
    else:
        stress_level = 10**b2 * specific_cycle_count**m2
    return stress_level

def damage_evaluation(stress, n_cycle, lin_band, m1, m2, b1, b2):
    """
    Evaluate the damage based on the Wöhler curve.
    Use the output of the interpolate_wholer_curve function to get m1, m2, b1, b2, lin_band.

    Args:
        stress (float): Stress level.
        n_cycle (float): Number of cycles applied at the stress level.
        lin_band (float): The point where the curve changes slope.
        m1 (float): Slope of the first segment of the curve.
        m2 (float): Slope of the second segment of the curve.
        b1 (float): Intercept of the first segment of the curve.
        b2 (float): Intercept of the second segment of the curve.
    Returns:
        float: Damage value (between 0 and 1).
    """
    n_cycle_max = cycle_count_at_stress_level(m1,m2,b1,b2,lin_band, stress)

    damage = n_cycle / n_cycle_max
    return damage

def goodman_equivalent_stress(sigma_max, sigma_min, ultimate_tensile_strength):
    """
    Calculate the Goodman equivalent stress.

    Args:
        sigma_min (float): Minimum stress in the cycle.
        sigma_max (float): Maximum stress in the cycle.
        sigma_uts (float): Ultimate tensile strength of the material.

    Returns:
        float: Goodman equivalent stress.
    """

    mean_strss = (sigma_max + sigma_min) / 2
    amp_stress = (sigma_max - sigma_min) / 2
    R = sigma_min / sigma_max
    print(f"R ratio: {R:.2f}")

    # Goodman Correction
    amp_stress_goodman = amp_stress * ultimate_tensile_strength / (ultimate_tensile_strength - abs(mean_strss))
    print(f"Goodman Corrected Amplitude Stress: {amp_stress_goodman:.3f} MPa")


    return amp_stress_goodman