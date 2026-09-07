import math
import pyshtools as pysh

egm = pysh.datasets.Earth.EGM2008() # Gravity data
egm24 = egm.pad(24)  # truncate to 24x24

LON0 = 0.0  # deg, 0 as a control variable

µ_E = 3.986004418e14  # m^3s^-2 -- G*M, Control variable, Standard Gravitational Parameter - mass of the earth times gravitational constant
R_E = 6378.137e3  # m, Control variable, equatorial sea-level radius of the earth
Ω_E = 7.2921159e-5  # rad/s Control variable, rotational rate of the earth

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

def gravityLookup(x, y, t):
    # Earth-fixed coordinates
    lon, lat, alt = coordConvert(x, y, t)

    # Geocentric distance
    r = math.hypot(x, y)

    # EGM2008 gravity in spherical coordinates.
    # omega=0 -> gravity only, no centrifugal term.
    g_r, g_theta, g_phi = pysh.gravmag.MakeGravGridPoint(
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

print(gravityLookup(R_E + 400e3, 0.0, 0.0))

# for i in range(100):
#     print(gravityLookup(R_E + 400e3+i*100, 0.2*i, 0.1*i))
