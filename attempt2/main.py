import math
import csv
import os

import numpy as np
from scipy.integrate import solve_ivp  # Integration

import pymsis  # Atmosphere
import pyshtools as pysh  # Gravity
import spiceypy as spice  # 3rd Body Locations
from scipy.interpolate import CubicSpline  # 3rd Body interpolation


################################
# User Values
################################

# SIMULATION
STOP_ALT = 100e3  # m, altitude at which to stop the simulation
MAX_SIM_TIME = 365.25 * 86400.0 * 17  # s, longest duration the simulation is allowed to run starting from t=0.0, (days/year*sec/day*)years max run time
NTRIALS = 8  # Number of trials to run per area/alt, changing date for atm+3rd body+radiation stochastisity. 

# Precomputed third-body ephemeris
EPHEMERIS_STEP = 3600.0  # s, 1 hour of simulation time for each location of the moon or sun
sunSpline = None
moonSpline = None

# INITIAL VALUES
LON0 = 0.0  # deg, 0 as a control variable
LAT0 = 0.0  # deg, ALWAYS 0 - WE ARE ASSUMING EQUATORIAL ORBIT NINCOMPOOP
# TODO: Set it to automatically download and update the most recent avalible data every time it's run, and update the DATE0_RANGE[1] accordingly
DATE0_RANGE = (np.datetime64("1969-01-01T00:00:00"), np.datetime64("2025-01-01T00:00:00")-np.timedelta64(int(MAX_SIM_TIME), "s"))  # datetime, Stochastic variable, Range of dates to start from, Limited by max data avalible - max-sim-time
DATE0: np.datetime64  # datetime, gets changed every trial -- kept here as a global.


# SATELLITE
AREAS = [10,15,20,25]  # m^2, Parametric values to loop over, Presented (ram) surface area of the satellite
AREA: float  # m^2, Current area value
ALT0S = [550e3]  # m, Parametric values to loop over, Altitude from surface
ALT0: float  # m, Current alt0 value
MASS = 1200  # kg, Control variable, Mass of satellite
CD = 2.2  # const, Control variable, Drag coefficient of sattelite - best to keep at 2.2 for FMF drag, 's a good general value


# EARTH
µ_E = 3.986004418e14  # m^3s^-2 -- G*M, Control variable, Standard Gravitational Parameter - mass of the earth times gravitational constant
R_E = 6378.137e3  # m, Control variable, equatorial sea-level radius of the earth
Ω_E = 7.2921159e-5  # rad/s Control variable, rotational rate of the earth

µ_SUN  = 1.32712440018e20       # m^3/s^2
µ_MOON = 4.9048695e12           # m^3/s^2


# TOOLS/HANDLES
rng = np.random.default_rng()  # RNG

logwriter = None  # : csv.writer
logfile = None  #  : path

egm = pysh.datasets.Earth.EGM2008() # Gravity data
egm24 = egm.pad(24)  # truncate to 24x24

spice.furnsh("naif0012.tls")
spice.furnsh("de440s.bsp")

################################
# Data Lookups
################################

def densityLookup(x, y, t):
    # For querying MSIS/pymsis for the air density at a given sattellite location and datetime
    
    lon, _, alt = coordConvert(x, y, t)
    
    # Inertial angle minus Earth's rotation -> Earth-fixed longitude
    
    rho = pymsis.calculate(
        simulationDate(t),  # Gets the current simulation date from the simulation elapsed time and init date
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
        omega=0.0  # makes sure I'm not accounting for rotation in these coordinates -- I'm using cartesian not lon-lat/theta-phi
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

def otherBodyPos(t):
    # Convert simulation time/date into seconds from ephemeris start.

    date = simulationDate(t)

    ephem_t = float(
        (date - DATE0_RANGE[0])
        / np.timedelta64(1, "s")
    )

    sun_pos = sunSpline(ephem_t)
    moon_pos = moonSpline(ephem_t)

    return sun_pos, moon_pos

def thirdBodyAcceleration(x, y, body_pos, mu_body):
    # Calculate differential third-body gravitational acceleration in the Earth-centered cartesian frame.

    bx, by, bz = body_pos

    # Satellite position.
    rs = np.array([x, y, 0.0])

    # Third body position relative to Earth.
    rb = np.array([bx, by, bz])

    # Vector from satellite to third body.
    r_sb = rb - rs

    # Magnitudes.
    r_b = np.linalg.norm(rb)
    r_sb_mag = np.linalg.norm(r_sb)

    # Third-body acceleration at satellite.
    a_sat = mu_body * r_sb / r_sb_mag**3

    # Acceleration of Earth toward third body.
    a_earth = mu_body * rb / r_b**3

    # Differential acceleration.
    a = a_sat - a_earth

    return a[0], a[1]

def thirdBodyLookup(x, y, t):
    sun_pos, moon_pos = otherBodyPos(t)

    ax_sun, ay_sun = thirdBodyAcceleration(
        x,
        y,
        sun_pos,
        µ_SUN
    )

    ax_moon, ay_moon = thirdBodyAcceleration(
        x,
        y,
        moon_pos,
        µ_MOON
    )

    return (
        ax_sun + ax_moon,
        ay_sun + ay_moon
    )

def buildEphemeris(startDate, endDate):
    # Build the splines to map out the positions of the sun and moon, interpolated between the real calculated values interspaced by EPHEMERIS_STEP

    startDate = np.datetime64(startDate, "us")
    endDate = np.datetime64(endDate, "us")

    total_seconds = (
        endDate - startDate
    ) / np.timedelta64(1, "s")

    times = np.arange(
        0.0,
        float(total_seconds) + EPHEMERIS_STEP,
        EPHEMERIS_STEP
    )

    sun_positions = np.empty((len(times), 3))
    moon_positions = np.empty((len(times), 3))

    for i, t in enumerate(times):

        date = startDate + np.timedelta64(
            int(t * 1e6),
            "us"
        )

        # Convert numpy datetime -> SPICE ET
        et = spice.str2et(
            str(date.astype("datetime64[s]"))
        )

        sun, _ = spice.spkpos(
            "SUN",
            et,
            "J2000",
            "NONE",
            "EARTH"
        )

        moon, _ = spice.spkpos(
            "MOON",
            et,
            "J2000",
            "NONE",
            "EARTH"
        )

        # SPICE returns km -> convert to m
        sun_positions[i] = np.asarray(sun) * 1000.0
        moon_positions[i] = np.asarray(moon) * 1000.0

    return (
        CubicSpline(times, sun_positions, axis=0),
        CubicSpline(times, moon_positions, axis=0)
    )

# TODO:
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

def simulationDate(t):
    # Gets the current simulation date from the simulation elapsed time and init date
    return np.datetime64(DATE0) + np.timedelta64(int(t * 1e6), "us")

def altitudeEvent(alt): # I'm not quite sure how this works, but it interfaces with scipy integration well for some reason
    # Used by the numerical integrator to stop propigation at a certain point -- generate an event.
    def event(t, state):
        x, y = state[:2]
        return coordConvert(x,y,t)[2] - alt  # Current Alt - Target Alt

    event.terminal = True  # Does this stop the integration? Yes
    event.direction = -1  # Does this trigger once this goes to the negative, positive, or exactly on the value? Negative (below)
    return event

def randomDate(init: np.datetime64, fin: np.datetime64):
    # Converts init and fin to 64 bit ints, gets an int between'em, and puts that back as a datetime
    init_s = init.astype("datetime64[s]").astype(np.int64)
    fin_s = fin.astype("datetime64[s]").astype(np.int64)
    
    random_s = int(rng.integers(init_s, fin_s))

    return np.datetime64(random_s, "s")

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
    x, y, vx, vy = state

    # -------------------------------------------------
    # GRAVITY
    # -------------------------------------------------

    ax_gravity, ay_gravity = gravityLookup(x, y, t)

    # -------------------------------------------------
    # ATMOSPHERE
    # -------------------------------------------------

    rho = densityLookup(x, y, t)

    # Atmosphere co-rotates with Earth.
    # omega x r:
    v_atm_x = -Ω_E * y
    v_atm_y =  Ω_E * x

    # Satellite velocity relative to atmosphere
    vrel_x = vx - v_atm_x
    vrel_y = vy - v_atm_y

    vrel = math.hypot(vrel_x, vrel_y)

    # -------------------------------------------------
    # DRAG
    # -------------------------------------------------

    drag_accel = (
        0.5
        * CD
        * AREA
        / MASS
        * rho
        * vrel**2
    )

    if vrel > 0.0:  # Protect against DIV0 -- basically impossible to occur but wtv
        ax_drag = -drag_accel * vrel_x / vrel
        ay_drag = -drag_accel * vrel_y / vrel
    else:
        ax_drag = 0.0
        ay_drag = 0.0
    
    # -------------------------------------------------
    # THIRD-BODY GRAVITY
    # -------------------------------------------------

    ax_3body, ay_3body = thirdBodyLookup(x, y, t)

    # -------------------------------------------------
    # TOTAL ACCELERATION
    # -------------------------------------------------

    ax = (
        ax_gravity
        + ax_drag
        + ax_3body
        #+ ax_srp
    )

    ay = (
        ay_gravity
        + ay_drag
        + ay_3body
        #+ ay_srp
    )
    
    # TODO: next_print never gets set back to 0 for other trials
    if t >= getattr(derivative, "next_print", 0):
            print(f"Day {t / 86400:.0f} | Altitude: {coordConvert(x,y,t)[2] / 1000:.2f} km | Rho: {rho:.2e}")
            derivative.next_print = t + 86400

    return [
        vx,
        vy,
        ax,
        ay
    ]

def integrate(initAlt, endAlt):
    # Finds the next positions of the satellite

    # Start in a circular orbit
    r0 = R_E + initAlt
    v0 = math.sqrt(µ_E / r0)

    derivative.next_print = 0.0
    
    state0 = [r0, 0.0, 0.0, v0]
    
    result = solve_ivp(
        derivative,
        (0.0,MAX_SIM_TIME),
        state0,
        method="DOP853",
        rtol=1e-8,
        atol=1e-3,
        events=altitudeEvent(endAlt),
        dense_output=True
    )

    if len(result.t_events[0]) == 0:
        print("Target altitude was not reached.")
        return None  # retun None with no event reached

    return result.t_events[0][0]  # Return the results of the integration given the stopping event, if it got a value by the event




################################
# Main
################################

if __name__ == "__main__":
    
    # Track sun/moon
    print("Building Sun/Moon ephemeris...")

    sunSpline, moonSpline = buildEphemeris(
        DATE0_RANGE[0],
        DATE0_RANGE[1]
    )

    
    file = genFile()  # NECESSARY
    
    # Changes ALT0 and AREA globally too
    for ALT0 in ALT0S:
        for AREA in AREAS:
            for trial in range(NTRIALS):
                DATE0 = randomDate(DATE0_RANGE[0], DATE0_RANGE[1])
                print(f"Trial: {ALT0//1000}km | {AREA}m^2 | {DATE0}")
                
                lifetime = integrate(ALT0,STOP_ALT)
                
                if lifetime is not None:
                    meanDecayRate = (ALT0 - STOP_ALT) / lifetime
                    log(ALT0, AREA, lifetime, meanDecayRate, DATE0)