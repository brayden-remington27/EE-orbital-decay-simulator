import pymsis
import numpy as np

print(pymsis.calculate(
    np.datetime64("2015-01-01T00:00:00", "s"),
    -100.0,
    50.0,
    60.0,
    version=2.1
    )[..., pymsis.Variable.MASS_DENSITY])