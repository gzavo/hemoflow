import argparse
import glob
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv


def mag(a: pv.pyvista_ndarray):
    "Returns the magnigude of an array of scalars/vectors."
    return np.sqrt((a * a).sum(axis=-1))


def calculate_mean(slice):
    slice["mean_pressure"] = slice["pressure [Pa]"] / slice["Area"]
    slice["mean_velocity"] = slice["velocity_magnitude"] / slice["Area"]
    slice["VFR"] = slice["mean_velocity"] * slice["Area"]


def poiseuille_1d(y, D=1.0, mu=1.0, dp=1.0, L=1.0):
    """
    Analytical 1D Poiseuille velocity profile between parallel plates.

    Parameters
    ----------
    y : float or ndarray
        Vertical coordinate(s), 0 <= y <= H.
    H : float
        Channel height.
    mu : float
        Dynamic viscosity.
    G : float
        Pressure gradient magnitude (dp/dx = -G).

    Returns
    -------
    u : float or ndarray
        Velocity at position y.
    """
    G = dp / L
    u = (G / (4.0 * mu)) * y * (D - y)
    return u


def main(path, npz="input/vox_pipe_c.npz", output="output", csv="output.csv"):
    stem = os.path.splitext(csv)[0]   # profile plot and data are written next to the CSV

    timesteps = glob.glob(os.path.join(path, output, "**/*.vti"), recursive=True)
    timesteps = sorted(timesteps)
    pointdata = pv.read(timesteps[-1])
    # The output grid may be in the units of the input STL (mm); put it back into m
    geom = np.load(os.path.join(path, npz))
    flags, dx_geom = geom["geometryFlag"], geom["dx"][0]
    pointdata.spacing = (dx_geom, dx_geom, dx_geom)
    pointdata.origin = tuple(geom["origin"])
    dx = pointdata.spacing[0]
    velocity_magnitude = mag(pointdata.point_data["velocity [m/s]"])
    pointdata.point_data["velocity_magnitude"] = velocity_magnitude
    voxeldata = pointdata.point_data_to_cell_data()
    threshold = voxeldata.threshold(value=0.0001, scalars="velocity_magnitude")
    # The output grid carries the physical origin of the geometry, so measure from its bounds
    x0, x1, y0, y1, z0, z1 = voxeldata.bounds
    x_bounds = x1 - x0
    y_mid, z_mid = (y0 + y1) / 2, (z0 + z1) / 2
    inlet_slice = threshold.slice(origin=[x0 + x_bounds / 4, y_mid, z_mid], normal=[1, 0, 0])
    outlet_slice = threshold.slice(origin=[x0 + 3 / 4 * x_bounds, y_mid, z_mid], normal=[1, 0, 0])
    inlet = inlet_slice.integrate_data()
    outlet = outlet_slice.integrate_data()
    calculate_mean(inlet)
    calculate_mean(outlet)
    pressure_drop = (inlet["mean_pressure"] - outlet["mean_pressure"])[0]

    rho_blood = 1055
    nu_blood = 3.22e-6
    L_dp = x_bounds / 2
    # Diameter of a circle with the area of the simulated lumen: fluid voxels (label >= 2)
    # in the geometry file at the two measurement cross-sections
    nx = flags.shape[0]
    lumen_area = np.mean([np.count_nonzero(flags[i] >= 2) for i in (nx // 4, 3 * nx // 4)]) * dx_geom**2
    D_pipe = np.sqrt(4 * lumen_area / np.pi)

    dp_Poiseuille = (8 * nu_blood * rho_blood * L_dp * outlet["VFR"][0]) / (
        3.14 * (D_pipe / 2) ** 4
    )
    dp_diff = abs(dp_Poiseuille - pressure_drop) / dp_Poiseuille

    velocity_profile = threshold.sample_over_line(
        pointa=[x0 + 3 / 4 * x_bounds, y_mid, z0],
        pointb=[x0 + 3 / 4 * x_bounds, y_mid, z1],
        resolution=200,
    )
    # Analytical profile centred on the lumen of the outlet slice
    z_c = (outlet_slice.bounds[4] + outlet_slice.bounds[5]) / 2
    analyitical_profile = poiseuille_1d(
        np.clip(velocity_profile.points[:, 2] - z_c + D_pipe / 2, 0, D_pipe),
        D_pipe,
        mu=nu_blood * rho_blood,
        dp=dp_Poiseuille,
        L=L_dp,
    )
    fig, ax = plt.subplots()
    ax.plot(velocity_profile.points[:, 2], velocity_profile["velocity_magnitude"])
    ax.plot(velocity_profile.points[:, 2], analyitical_profile)
    ax.set(xlabel="Z coordinate", ylabel="Velocity magnitude (m/s)")
    ax.grid()

    fig.savefig(f"{stem}_profile.png")

    np.savetxt(f"{stem}_profile.csv", velocity_profile["velocity_magnitude"], delimiter=",")

    print(f"Pipe diameter {D_pipe}")
    print(f"Distance between measurement {L_dp}")
    print(f"Pressure drop from Poiseuille equation (without stent) {dp_Poiseuille}")
    print(f"Pressure drop for pipe {pressure_drop}")
    print(f"Relative difference between analyitcal and numerical {dp_diff * 100:.4}%")
    print(f"Inlet VFR: {inlet['VFR'][0]:.4} m3/s")
    print(f"Outlet VFR: {outlet['VFR'][0]:.4} m3/s")

    dataframe = pd.DataFrame(
        {
            "inlet_VFR": [inlet["VFR"][0]],
            "outlet_VFR": [outlet["VFR"][0]],
            "pressure_drop": [pressure_drop],
            "pressure_drop_poiseuille": [dp_Poiseuille],
            "pressure_drop_diff": [dp_diff],
        }
    )

    dataframe.to_csv(csv)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("d", default="./", help="Path to directory", type=str)

    parser.add_argument("--npz", default="input/vox_pipe_c.npz", help="Geometry file, relative to the case directory")
    parser.add_argument("--output", default="output", help="Output directory, relative to the case directory")
    parser.add_argument("--csv", default="output.csv", help="Result CSV; the profile plot and data go next to it as <name>_profile.png/.csv")
    args = parser.parse_args()

    main(path=os.path.abspath(args.d), npz=args.npz, output=args.output, csv=args.csv)
