import numpy as np
import pandas as pd
import os

import attempt1.descent as descent

########################################
# User Params
########################################

# Earth
MU = 3.986004418e14      # m^3/s^2
R_E = 6378000            # m

# Satellite
MASS = 420000            # kg
AREAS = [1000]           # m^2
ALTITUDES = [200000]     # m
CD = 2.2

# Simulation
DT = 1 # Seconds
TRIAL_N = 8
STOP_ALT = 100.0 # km
DATE_RANGE = (np.datetime64("1969-01-01T00:00:00", 's'), np.datetime64("2025-12-31T23:59:59", 's'))  # basically full range of avalible data
rng = np.random.default_rng()



########################################
# Main Experement Loop
########################################

# if the simulation length goes beyond the total stored atmospheric data just loop back. The data starts around 1969, so the max height would be around 600km to decay before ~2020
def parametricAnalysis(initAlts: list[float], surfaceAreas: list[float], initDateRange: tuple[np.datetime64, np.datetime64]) -> list:
    # Empty 3D Array: (altitude, area, trialN) = pressure
    trials = []
    # Loop for each trial IV val
    for initAlt in initAlts:
        trials.append([])
        for area in surfaceAreas:
            trials[-1].append([])
            for _ in range(TRIAL_N):  # Each trial in here:
                # Stochastic Variables:
                initDatetime = randomDatetime(initDateRange[0], initDateRange[1])
                
                # MAIN CALCULATION
                decayTime = descent.timeToAlt(STOP_ALT, initAlt, area, initDatetime)
                trials[-1][-1].append(decayTime)
                
    return trials

########################################
# Misc
########################################

def randomDatetime(start, end):
    start_dt = np.datetime64(start, 's')
    end_dt = np.datetime64(end, 's')
    
    # Converting to int64 views to perform integer operations
    low = start_dt.view(np.int64)
    high = end_dt.view(np.int64)
    
    # Generate random integer offsets in seconds
    rng = np.random.default_rng()
    random_secs = rng.integers(low, high)
    
    # back into numpy datetime64 format
    return random_secs.astype('datetime64[s]')

########################################
# Begin
########################################

if __name__ == "__main__":
    data = parametricAnalysis(AREAS, ALTITUDES, DATE_RANGE)
    for altitude in data:
        print()
        for area in altitude:
            print(area)

