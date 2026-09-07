import math
import numpy as np
import pymsis
from scipy.integrate import solve_ivp
import pyshtools as pysh

# ---------------- Constants ----------------
MU = 3.986004418e14       # m^3/s^2, Earth gravitational parameter
R_E = 6378.137e3          # m, Earth equatorial radius
OMEGA_EARTH = 7.2921159e-5  # rad/s, Earth rotation rate

CD = 2.2                  # dimensionless
MASS = 435_000.0          # kg
AREA = 1500.0              # m^2

# Initial Earth-fixed longitude, degrees
LON0 = 0.0
LAT = 0.0                 # degrees; 2-D model is equatorial


egm = pysh.datasets.Earth.EGM2008() # Gravity data
egm24 = egm.pad(24)  # truncate to 24x24

# ---------------- Atmosphere ----------------
def density(time, x, y, h):
    """NRLMSIS density. h is converted from m -> km for MSIS."""
    
    # Inertial angle minus Earth's rotation -> Earth-fixed longitude
    theta = OMEGA_EARTH * time
    longitude = math.degrees(math.atan2(y, x) - theta) + LON0

    rho = pymsis.calculate(
        np.datetime64(INIT_DATE) +
        np.timedelta64(int(time * 1e6), "us"),
        longitude,
        LAT,
        h / 1000.0,                  # m -> km for MSIS
        version=2.1
    )

    # MASS_DENSITY is kg/m^3
    return float(np.squeeze(rho[..., pymsis.Variable.MASS_DENSITY]))

def coordConvert(x, y, t):
    # Returns the given earth-surface-centric coordinate of the satellite given its (x,y) coords and time, taking into account earth's rotation
    lat = 0
    
    # Inertial angle minus Earth's rotation -> Earth-fixed longitude
    theta = OMEGA_EARTH * t
    lon = math.degrees(math.atan2(y, x) - theta) + LON0
    lon = (lon + 180) % 360 - 180  # make sure it wraps [-180, 180)
    
    # Altitude from x/y hypotonuse
    r = math.hypot(x, y)
    alt = r - R_E
    # r and alt are in meters, not km
    return lon, lat, alt  # technically returns a tuple, but you can get them individually too, as: x, y, z = func()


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
    theta = OMEGA_EARTH * t

    gx = (
        math.cos(theta) * gx_ecef
        - math.sin(theta) * gy_ecef
    )

    gy = (
        math.sin(theta) * gx_ecef
        + math.cos(theta) * gy_ecef
    )

    return gx, gy

# ---------------- Equations of motion ----------------
def derivatives(t, state):
    x, y, vx, vy = state

    # Position/altitude: m
    r = math.hypot(x, y)
    h = r - R_E

    # Gravity: m/s^2
    # factor = -MU / r**3
    # ax_gravity = factor * x
    # ay_gravity = factor * y
    
    ax_gravity, ay_gravity = gravityLookup(x, y, t)

    # Atmosphere co-rotates with Earth.
    # v_atm = omega x r, units m/s
    v_atm_x = -OMEGA_EARTH * y
    v_atm_y =  OMEGA_EARTH * x

    # Relative velocity between satellite and atmosphere: m/s
    vrel_x = vx - v_atm_x
    vrel_y = vy - v_atm_y
    vrel = math.hypot(vrel_x, vrel_y)

    # Atmospheric density: kg/m^3
    rho = density(t, x, y, h)

    # Drag acceleration magnitude: m/s^2
    drag_accel = (0.5 * rho * vrel**2 * CD * AREA) / MASS

    # Drag acts opposite relative velocity
    ax_drag = -drag_accel * vrel_x / vrel
    ay_drag = -drag_accel * vrel_y / vrel
    
    if t >= getattr(derivatives, "next_print", 0):
        print(f"Day {t / 86400:.0f} | Altitude: {h / 1000:.2f} km | Rho: {rho}")
        derivatives.next_print = t + 86400

    """
    General overview of what the final product should be
    # 1. Earth gravity
    a_earth = earth_gravity(...)

    # 2. Atmospheric drag
    a_drag = atmospheric_drag(...)

    # 3. Sun + Moon gravity
    a_sun = third_body_gravity(...)
    a_moon = third_body_gravity(...)

    # 4. Solar radiation pressure
    a_srp = solar_radiation_pressure(...)

    # Total acceleration
    acceleration = (
        a_earth
        + a_drag
        + a_sun
        + a_moon
        + a_srp
    )

    return [vx, vy, acceleration_x, acceleration_y]
    """
    
    return [vx, vy,
            ax_gravity + ax_drag,
            ay_gravity + ay_drag]


# ---------------- Altitude event ----------------
def altitude_event(target_alt):
    def event(t, state):
        x, y = state[:2]
        return math.hypot(x, y) - R_E - target_alt

    event.terminal = True
    event.direction = -1
    return event

def orbital_info(state):
    x, y, vx, vy = state

    r = math.hypot(x, y)                 # m
    v2 = vx**2 + vy**2                   # (m/s)^2

    # Specific orbital energy: m^2/s^2
    energy = v2 / 2 - MU / r

    # Semimajor axis: m
    a = -MU / (2 * energy)

    # Equivalent circular-orbit altitude: km
    mean_alt = (a - R_E) / 1000.0

    return mean_alt, a
# ---------------- Main function ----------------
def timeToAlt(stoppageAlt, initAlt, area, initDatetime):
    """
    Returns seconds required to reach stoppageAlt.

    Altitudes/area:
        m, m^2
    Time:
        seconds
    Date:
        np.datetime64
    """

    global AREA, INIT_DATE
    AREA = area
    INIT_DATE = initDatetime

    # Start in a circular orbit
    r0 = R_E + initAlt
    v0 = math.sqrt(MU / r0)

    state0 = [r0, 0.0, 0.0, v0]

    result = solve_ivp(
        derivatives,
        (0.0, 365.25 * 86400.0 * 1),       # years max run time, seconds
        state0,
        method="DOP853",
        rtol=1e-8,
        atol=1e-3,
        events=altitude_event(stoppageAlt),
        dense_output=True
    )
    mean_alt, a = orbital_info(result.y[:, -1])

    print(f"Final mean altitude: {mean_alt:.2f} km")
    print(f"Semimajor axis: {a / 1000:.2f} km")
    
    for day in range(0, (int(result.t[-1] / 86400) + 1), 5):
        state = result.sol(day * 86400)
        mean_alt, _ = orbital_info(state)
        print(f"Day {day:4d} | Mean altitude: {mean_alt:.2f} km")

    if len(result.t_events[0]) == 0:
        print("Target altitude was not reached.")
        return None

    return result.t_events[0][0]


# ---------------- Test ----------------
if __name__ == "__main__":
    INIT_DATE = np.datetime64("2000-01-01T00:00:00")

    time = timeToAlt(
        stoppageAlt=100e3,       # m
        initAlt=400e3,           # m
        area=1500.0,              # m^2
        initDatetime=INIT_DATE
    )

    if time is not None:
        print(f"Time to target: {time / 86400:.2f} days")