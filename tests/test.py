import math
import numpy as np
import pymsis

MU = 3.986004418e14
R_E = 6378.137e3
CD = 2.2
MASS = 450000  # kg

init_altitude = 400e3
target_altitude = 100e3

area = 500
init_datetime = np.datetime64("2026-01-01T00:00:00")

r0 = R_E + init_altitude

x0 = r0
y0 = 0.0

v0 = math.sqrt(MU / r0)

vx0 = 0.0
vy0 = v0

def density(current_datetime, x, y):
    r = np.hypot(x, y)
    h = r - R_E

    longitude = math.degrees(math.atan2(y, x))
    latitude = 0.0

    output = pymsis.calculate(
        current_datetime,
        longitude,
        latitude,
        h / 1000.0,
        version=2.1,
    )

    rho = output[..., pymsis.Variable.MASS_DENSITY]

    return float(np.squeeze(rho))

rho = density(init_datetime, x0, y0)
print(f"Altitude = {init_altitude/1000:.1f} km, density = {rho:.3e} kg/m^3")