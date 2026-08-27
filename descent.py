########################################
# RKV89 Integration
########################################

from scipy.integrate import solve_ivp
from EEFinal import np, MU, R_E, CD, AREAS, MASS
import numpy as np
import math
import pymsis

r = 0
h = 0

def density(x: float, y: float, time: np.datetime64):
    # Get from the NRLMSIS
    longitude = math.degrees(math.atan2(y, x))  # -180 to +180 range from radians
    latitude = 0
    
    #TODO: Turn individual per-timestep calulation with an initial massive lookup table and 
    # tri-linear interpolation for any state inbetween the stored values
    return pymsis.calculate(
        time,
        longitude,
        latitude,
        h,
        version=2.1,  #TODO: MAKE SURE ITS VERSION 2.1 OR RECENT DATE DATA AREN'T AVALIBLE
    )
    
    
#TODO: Edit to change based on the more detailed aspects given:
    # Gravitational changes based on longitude around equator (earth is a messy blob)
    # Gravitational influence from other bodies
    # Solar pressure
    
    # The real-world data from NRLMSIS should account for basically all atmosphere details without needing independent calculations
# def derivatives(state):

#     x, y, vx, vy = state

#     global r
#     global h
#     r = np.sqrt(x*x + y*y)
#     h = r - R_E

#     rho = density(x, y)

#     v = np.sqrt(vx*vx + vy*vy)

#     ax_gravity = -MU * x / r**3
#     ay_gravity = -MU * y / r**3

#     drag = 0.5 * CD * AREA / MASS * rho * v

#     ax_drag = -drag * vx
#     ay_drag = -drag * vy

#     ax = ax_gravity + ax_drag
#     ay = ay_gravity + ay_drag

#     return np.array([vx, vy, ax, ay])

def integrate(state):
    pass

def timeToAlt(stoppageAlt: float, initAlt: float, area: float, initDatetime: np.datetime64):
    while h > stoppageAlt:
        pass
    return 0