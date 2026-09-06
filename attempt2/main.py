import math
import os
import numpy as np
import pymsis
from scipy.integrate import solve_ivp

################################
# User Values
################################

# INITIAL VALUES
LON0 = 0.0  # deg, 0 as a control variable
LAT0 = 0.0  # deg, ALWAYS 0 - WE ARE ASSUMING EQUATORIAL ORBIT NINCOMPOOP
DATE0_RANGE = (np.datetime64("1969-01-01T00:00:00"), np.datetime64("2025-01-01T00:00:00"))  # datetime, Stochastic variable, Range of dates to start from, loop back to beginning if finished

# SATELLITE
AREA = []  # m^2, Parametric values to loop over, Presented (ram) surface area of the satellite
ALT0 = []  # km, Parametric values to loop over, Altitude from surface,
MASS = 5  # kg, Control variable, Mass of satellite
CD = 2.2  # const, Control variable, Drag coefficient of sattelite - best to keep at 2.2 for FMF drag, 's a good general value

# EARTH
µ_E = 3.986004418e14  # m^3s^-2 -- G*M, Control variable, Standard Gravitational Parameter - mass of the earth times gravitational constant
R_E = 6378.137e3  # m, Control variable, equatorial sea-level radius of the earth
Ω_E = 7.2921159e-5  # rad/s Control variable, rotational rate of the earth




# TOOLS/HANDLES
rng = np.random.default_rng()


################################
# Data Lookups
################################

def densityLookup(x, y, t):
    # For querying MSIS/pymsis for the air density at a given sattellite location and datetime
    pass

def gravityLookup():
    # For querying the gravitational acceleration at a given sattellite location
    pass

def otherBodyLookup():
    # For querying the position of other relavent bodies that may influence the sattelite's orbit
    pass

def radiationLookup():
    # For querying the solar radiation pressure at at a given sattellite location and datetime
    pass

################################
# General Tools
################################

def coordLookup(x, y, t):
    # Returns the given earth-surface-centric coordinate of the satellite given its (x,y) coords and time, taking into account earth's rotation
    lat = 0
    
    # Inertial angle minus Earth's rotation -> Earth-fixed longitude
    theta = Ω_E * t
    lon = math.degrees(math.atan2(y, x) - theta) + LON0
    lon = (lon + 180) % 360 - 180  # make sure it wraps [-180, 180)
    
    # Altitude from x/y hypotonuse
    r = math.hypot(x, y)
    alt = r - R_E
    return lon, lat, alt  # technically returns a tuple, but you can get them individually too, as: x, y, z = func()

def altitudeEvent():
    # Used by the numerical integrator to stop propigation at a certain point -- generate an event.
    pass

def randomDate(init: np.datetime64, fin: np.datetime64):
    # Converts init and fin to 64 bit ints, gets an int between'em, and puts that back as a datetime
    return rng.integers(init.astype("int64"), fin.astype("int64")).astype("Datetime64[s]")

def genFile(base="log", ext=".csv", folder="logs"):
    # Make sure "logs" folder exists
        if not os.path.exists(folder):
            os.makedirs(folder)
        
        counter = 1
        
        # Loop indefinitely until a unique filename is found
        while True:
            filename = f"{base}{counter}{ext}"
            filepath = os.path.join(folder, filename)
            
            # Check if the file already exists in the current directory
            print(filepath)
            if not os.path.exists(filepath):
                # Create and open the new file safely
                with open(filepath, 'w') as f:
                    f.write(f"This is {filename}\n")
                print(f"Successfully created: {filename}")
                return filename  # Can return name of file once created too.
                
            counter += 1

    
################################
# Calculations
################################

def derrivative():
    # Gives the rate of change [vx,vy,ax,ay] of the state variables [x,y,vx,vy], in order to integrate to find the next position that the satellite will be in
    pass

def integrate():
    # Finds the next position of the satellite
    pass





################################
# Main
################################

if __name__ == "__main__":
    pass