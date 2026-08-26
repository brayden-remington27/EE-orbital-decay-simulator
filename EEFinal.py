import numpy as np
import pandas as pd
import os

import descent

########################################
# User Params
########################################

# Earth
MU = 3.986004418e14      # m^3/s^2
R_E = 6378000            # m

# Satellite
MASS = 420000            # kg
AREA = 1000              # m^2
CD = 2.2

# Simulation
DT = 1 # Seconds