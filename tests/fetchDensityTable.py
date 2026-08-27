#!/usr/bin/env python3

"""
Generate NRLMSIS atmospheric mass-density data.

Location:
    50° N, 100° W

Times:
    00:00 UTC on the first day of every month
    January 2015 through December 2020

Altitudes:
    5 km through 500 km, every 5 km

Output:
    nrlmsis_density.csv

Columns:
    year,month,altitude,density

Density:
    Total mass density in kg/m^3
"""

import csv
from datetime import datetime

import numpy as np
import pymsis


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

LATITUDE = 50.0
LONGITUDE = -100.0  # 100° W

START_YEAR = 2015
END_YEAR = 2020

ALTITUDES_KM = np.arange(5.0, 500.0 + 5.0, 5.0)

OUTPUT_FILE = "nrlmsis_density.csv"


# ---------------------------------------------------------------------------
# Generate dates: first day of every month at 00:00 UTC
# ---------------------------------------------------------------------------

dates = np.array(
    [
        np.datetime64(f"{year:04d}-{month:02d}-01T00:00")
        for year in range(START_YEAR, END_YEAR + 1)
        for month in range(1, 13)
    ]
)

# ---------------------------------------------------------------------------
# Run NRLMSIS
#
# We pass all dates and all altitudes at once. Because the date, longitude,
# latitude, and altitude arrays have different lengths, pymsis uses its
# grid mode and returns:
#
#     [date, longitude, latitude, altitude, variable]
#
# The MASS_DENSITY variable is the first/appropriate MSIS output variable.
# ---------------------------------------------------------------------------

output = pymsis.calculate(
    dates,
    LONGITUDE,
    LATITUDE,
    ALTITUDES_KM,
    version=2.1,
)

density = output[..., pymsis.Variable.MASS_DENSITY]

# Remove the singleton longitude/latitude dimensions.
density = density[:, 0, 0, :]


# ---------------------------------------------------------------------------
# Write CSV
# ---------------------------------------------------------------------------

with open(OUTPUT_FILE, "w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "year",
        "month",
        "altitude",
        "density",
    ])

    for date_index, date in enumerate(dates):
        # numpy datetime64 -> Python-readable year/month
        date_str = np.datetime_as_string(date, unit="D")
        year, month, _ = map(int, date_str.split("-"))

        for altitude_index, altitude in enumerate(ALTITUDES_KM):
            writer.writerow([
                year,
                month,
                int(altitude),
                f"{density[date_index, altitude_index]:.12e}",
            ])


print(f"Wrote {len(dates) * len(ALTITUDES_KM):,} rows to {OUTPUT_FILE}")