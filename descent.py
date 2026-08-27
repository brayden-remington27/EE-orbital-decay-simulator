########################################
# RKV89 Integration
########################################

from scipy.integrate import solve_ivp
from EEFinal import np, MU, R_E, CD, AREA, MASS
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
        lon=longitude,
        lat=latitude,
        alt=h,
        version=2.1,
    )
    
    
#TODO: Edit to change based on the more detailed aspects given
def derivatives(state):

    x, y, vx, vy = state

    global r
    global h
    r = np.sqrt(x*x + y*y)
    h = r - R_E

    rho = density(x, y)

    v = np.sqrt(vx*vx + vy*vy)

    ax_gravity = -MU * x / r**3
    ay_gravity = -MU * y / r**3

    drag = 0.5 * CD * AREA / MASS * rho * v

    ax_drag = -drag * vx
    ay_drag = -drag * vy

    ax = ax_gravity + ax_drag
    ay = ay_gravity + ay_drag

    return np.array([vx, vy, ax, ay])

def integrate(state):
    pass

