########################################
# RKV89 Integration
########################################

from scipy.integrate import solve_ivp
from EEFinal import np, MU, CD, AREA, MASS

def density(x, y):
    # Get from the US 1976 standard atmosphere
    pass

def derivatives(state):

    x, y, vx, vy = state

    r = np.sqrt(x*x + y*y)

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
    