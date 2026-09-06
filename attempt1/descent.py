########################################
# DOP853 Integration
########################################

from scipy.integrate import solve_ivp
from attempt1.EEFinal import MU, R_E, CD, MASS
import numpy as np
import math
import pymsis

r = 0
h = 0
x = 0
y = 0
vx = 0
vy = 0

def density(time: np.datetime64):
    # Get from the NRLMSIS
    
    global x,y,r,h
    longitude = math.degrees(math.atan2(y, x))  # get -180 to +180 range from radians
    latitude = 0
    
    #TODO: Turn individual per-timestep calulation with an initial massive lookup table and 
    # tri-linear interpolation for any state inbetween the stored values
    return pymsis.calculate(
        time,
        longitude,
        latitude,
        h/1000,  # convert m to km
        version=2.1,  #TODO: MAKE SURE ITS VERSION 2.1 OR RECENT-DATE DATA AREN'T AVALIBLE
    )
    
    
#TODO: Edit to change based on the more detailed aspects given:
    # Gravitational changes based on longitude around equator (earth is a messy blob)
    # Gravitational influence from other bodies
    # Solar pressure
    
    # The real-world data from NRLMSIS should account for basically all atmosphere details without needing independent calculations
def derivatives(area):

    global r,h
    r = np.sqrt(x**2 + y**2)
    h = r - R_E

    rho = density(x, y)

    v = np.sqrt(vx**2 + vy**2)

    ax_gravity = -MU * x / r**3
    ay_gravity = -MU * y / r**3

    drag = 0.5 * CD * area / MASS * rho * v

    ax_drag = -drag * vx
    ay_drag = -drag * vy

    ax = ax_gravity + ax_drag
    ay = ay_gravity + ay_drag

    return np.array([vx, vy, ax, ay])

def integrate(state, area):
    return solve_ivp(
        fun=derivatives
    )

def timeToAlt(stoppageAlt: float, initAlt: float, area: float, initDatetime: np.datetime64):
    while h > stoppageAlt:
        pass
    return 0