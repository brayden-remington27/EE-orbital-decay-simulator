import math
import csv
import os

import numpy as np
from scipy.integrate import solve_ivp  # Integration

import pymsis  # Atmosphere
import pyshtools as pysh  # Gravity


################################
# User Values
################################

# INITIAL VALUES
LON0 = 0.0  # deg, 0 as a control variable
LAT0 = 0.0  # deg, ALWAYS 0 - WE ARE ASSUMING EQUATORIAL ORBIT NINCOMPOOP
DATE0_RANGE = (np.datetime64("1969-01-01T00:00:00"), np.datetime64("2025-01-01T00:00:00"))  # datetime, Stochastic variable, Range of dates to start from, loop back to beginning if finished
DATE0: np.datetime64  # datetime, gets changed every trial -- kept here as a global.

# SATELLITE
AREAS = [5, 10, 15, 20, 25, 30]  # m^2, Parametric values to loop over, Presented (ram) surface area of the satellite
AREA: float  # m^2, Current area value
ALT0S = [300e3, 350e3, 400e3, 450e3, 500e3, 550e3, 600e3]  # m, Parametric values to loop over, Altitude from surface
ALT0: float  # m, Current alt0 value
MASS = 5  # kg, Control variable, Mass of satellite
CD = 2.2  # const, Control variable, Drag coefficient of sattelite - best to keep at 2.2 for FMF drag, 's a good general value

# EARTH
µ_E = 3.986004418e14  # m^3s^-2 -- G*M, Control variable, Standard Gravitational Parameter - mass of the earth times gravitational constant
R_E = 6378.137e3  # m, Control variable, equatorial sea-level radius of the earth
Ω_E = 7.2921159e-5  # rad/s Control variable, rotational rate of the earth

# SIMULATION
STOP_ALT = 100e3


# TOOLS/HANDLES
rng = np.random.default_rng()  # RNG

logwriter = None  # : csv.writer
logfile = None  #  : path

egm = pysh.datasets.Earth.EGM2008() # Gravity data
egm24 = egm.pad(24)  # truncate to 24x24

################################
# Data Lookups
################################

def densityLookup(x, y, t):
    # For querying MSIS/pymsis for the air density at a given sattellite location and datetime
    
    lon, _, alt = coordConvert(x, y, t)
    
    # Inertial angle minus Earth's rotation -> Earth-fixed longitude
    
    rho = pymsis.calculate(
        np.datetime64(DATE0) +
        np.timedelta64(int(t * 1e6), "us"),
        lon,
        LAT0,
        alt / 1000.0,  # m -> km for MSIS
        version=2.1
    )

    # MASS_DENSITY is kg/m^3
    return float(np.squeeze(rho[..., pymsis.Variable.MASS_DENSITY]))

def gravityLookup(x, y, t):
    # For querying the gravitational acceleration at a given sattellite location
    # Earth-fixed coordinates
    lon, lat, alt = coordConvert(x, y, t)

    # Geocentric distance
    r = math.hypot(x, y)

    # EGM2008 gravity in spherical coordinates.
    # omega=0 -> gravity only, no centrifugal term.
    g_r, g_theta, g_phi = pysh.gravmag.MakeGravGridPoint(  # pyshtool's 
        egm24.coeffs,
        egm24.gm,
        egm24.r0,
        r,
        lat,
        lon,
        lmax=24,
        omega=0.0
    )

    # Spherical -> Earth-fixed Cartesian x/y
    lon_rad = math.radians(lon)

    gx_ecef = (
        g_r * math.cos(lon_rad)
        - g_phi * math.sin(lon_rad)
    )

    gy_ecef = (
        g_r * math.sin(lon_rad)
        + g_phi * math.cos(lon_rad)
    )

    # ECEF -> inertial
    theta = Ω_E * t

    gx = (
        math.cos(theta) * gx_ecef
        - math.sin(theta) * gy_ecef
    )

    gy = (
        math.sin(theta) * gx_ecef
        + math.cos(theta) * gy_ecef
    )

    return gx, gy

def otherBodyLookup():
    # For querying the position of other relavent bodies that may influence the sattelite's orbit
    pass

def radiationLookup():
    # For querying the solar radiation pressure at at a given sattellite location and datetime
    pass

################################
# General Tools
################################

def coordConvert(x, y, t):
    # Returns the given earth-surface-centric coordinate of the satellite given its (x,y) coords and time, taking into account earth's rotation
    lat = 0
    
    # Inertial angle minus Earth's rotation -> Earth-fixed longitude
    theta = Ω_E * t
    lon = math.degrees(math.atan2(y, x) - theta) + LON0
    lon = (lon + 180) % 360 - 180  # make sure it wraps [-180, 180)
    
    # Altitude from x/y hypotonuse
    r = math.hypot(x, y)
    alt = r - R_E
    # r and alt are in meters, not km
    return lon, lat, alt  # technically returns a tuple, but you can get them individually too, as: x, y, z = func()

def altitudeEvent(alt): # I'm not quite sure how this works, but it interfaces with scipy integration well for some reason
    # Used by the numerical integrator to stop propigation at a certain point -- generate an event.
    def event(t, state):
        x, y = state[:2]
        return coordConvert(x,y,t)[2]

    event.terminal = True  # Does this stop the integration? Yes
    event.direction = -1  # Does this trigger once this goes to the negative, positive, or exactly on the value? Negative (below)
    return event

def randomDate(init: np.datetime64, fin: np.datetime64):
    # Converts init and fin to 64 bit ints, gets an int between'em, and puts that back as a datetime
    init_s = np.datetime64(init, "s").astype(np.int64)
    fin_s = np.datetime64(fin, "s").astype(np.int64)

    return np.datetime64(
        rng.integers(init_s, fin_s), "s")

def genFile(base="log", ext=".csv", folder="logs"):
    # Generates the next log file for the analysis at the beginning of the run
    
    global logwriter, logfile
    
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
            
            # Referencing the global logfile and writer
            # Create and open the new file
            logfile = open(filepath, 'w', newline='')
            logwriter = csv.writer(logfile)
            logwriter.writerow(['Altitude (m)', 'Area (m^2)', 'Lifetime (s)', 'decayRate (m/s)', 'startDatetime'])
            logfile.flush()  # Ensures that data is going to the file instead of just ram
            
            print(f"Successfully created: {filename}")
            
            return filepath  # Can return name of file once created too.
            
        counter += 1

def log(alt, area, lifetime, decayRate, startDatetime):
    logwriter.writerow([alt, area, lifetime, decayRate, startDatetime])
    logfile.flush()  # Ensures that data is going to the file instead of just ram

################################
# Calculations
################################

def derivative(t, state):
    # Gives the rate of change [vx,vy,ax,ay] of the state variables [x,y,vx,vy], in order to integrate to find the next position that the satellite will be in
    pass

def integrate(initAlt, endAlt):
    # Finds the next positions of the satellite

    # Start in a circular orbit
    r0 = R_E + initAlt
    v0 = math.sqrt(µ_E / r0)

    state0 = [r0, 0.0, 0.0, v0]

    result = solve_ivp(
        derivative,
        (0.0, 365.25 * 86400.0 * 1),       # starting from t=0.0, (days/year*sec/day*)years max run time, seconds
        state0,
        method="DOP853",
        rtol=1e-8,
        atol=1e-3,
        events=altitudeEvent(endAlt),
        dense_output=True
    )
    
    return result.t_evets[0][0]  # Return the results of the integration given the stopping event.





################################
# Main
################################

if __name__ == "__main__":
    file = genFile()  # NECESSARY
    
    # Changes ALT0 and AREA globally too
    for ALT0 in ALT0S:
        for AREA in AREAS:
            DATE0 = randomDate(DATE0_RANGE[0], DATE0_RANGE[0])
            
            lifetime = integrate(ALT0,STOP_ALT)
            meanDecayRate = (ALT0-STOP_ALT)/lifetime
            
            log(ALT0, AREA, lifetime, meanDecayRate, DATE0)