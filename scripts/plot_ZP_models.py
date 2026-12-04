"""Plot full and latitude-collapsed Zhang--Paxton electron models.

One 12-panel polar figure is written for each integer Kp from 0 through 9. The
full model retains magnetic-latitude structure. Each collapsed model has one
value per MLT, repeated over latitude only for polar display. Robinson and
strict-domain Fang conductances use the same full Zhang--Paxton precipitation.
"""

#%% Imports

from argparse import ArgumentParser
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from polplot import pp
from icphysics import (
    collapse_zhang_paxton, fang_2025_conductance, hall, ped, zhang_paxton,
)
from icphysics.zhang_paxton_collapse import (
    DEFAULT_MLAT_STEP_DEGREES,
    regular_latitude_grid,
)


# polplot enables TeX and Verdana globally on import. These figures need
# neither, and these settings make rendering portable to compute nodes.
plt.rcParams["text.usetex"] = False
plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]


#%% Plotting defaults

REPOSITORY = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = REPOSITORY / "figures/zhang_paxton_models"
KP_VALUES = tuple(range(10))
DEFAULT_MLT_STEP_HOURS = 0.1
DEFAULT_PLOT_MLAT_STEP_DEGREES = 0.25
DEFAULT_MAGNETIC_FIELD_MICROTESLA = 50.0

PANELS = (
    ("full_energy", "Full mean energy", "keV", "energy"),
    ("full_flux", "Full energy flux", r"mW m$^{-2}$", "flux"),
    ("area_mean_energy", "Collapsed area-mean energy", "keV", "energy"),
    ("q_weighted_energy", "Collapsed Q-weighted energy", "keV", "energy"),
    (
        "conductance_effective_energy",
        "Collapsed conductance-effective energy\n(reverse Robinson)",
        "keV",
        "energy",
    ),
    (
        "maximum_energy",
        "Collapsed selected-interval maximum energy",
        "keV",
        "energy",
    ),
    ("robinson_hall", "Zhang–Paxton → Robinson Hall", "S", "conductance"),
    (
        "robinson_pedersen",
        "Zhang–Paxton → Robinson Pedersen",
        "S",
        "conductance",
    ),
    ("hall_pedersen_ratio", "Robinson Hall / Pedersen", "1", "ratio"),
    ("fang_hall", "Zhang–Paxton → Fang Hall", "S", "conductance"),
    ("fang_pedersen", "Zhang–Paxton → Fang Pedersen", "S", "conductance"),
    ("fang_hall_pedersen_ratio", "Fang Hall / Pedersen", "1", "ratio"),
)


#%% Model grid and calculations

def regular_grid(
    mlt_step=DEFAULT_MLT_STEP_HOURS,
    mlat_step=DEFAULT_PLOT_MLAT_STEP_DEGREES,
):
    """Return cell-centre and cell-edge grids over 50--90 degrees MLAT."""

    if not np.isfinite(mlt_step) or mlt_step <= 0:
        raise ValueError("mlt_step must be positive and divide 24 hours")
    number_of_mlt_cells = int(round(24 / mlt_step))
    if not np.isclose(number_of_mlt_cells * mlt_step, 24):
        raise ValueError("mlt_step must be positive and divide 24 hours")

    if not np.isfinite(mlat_step) or mlat_step <= 0:
        raise ValueError("mlat_step must be positive and divide 40 degrees")
    number_of_mlat_cells = int(round(40 / mlat_step))
    if not np.isclose(number_of_mlat_cells * mlat_step, 40):
        raise ValueError("mlat_step must be positive and divide 40 degrees")

    mlt_edges = np.linspace(0, 24, number_of_mlt_cells + 1)
    mlt = (mlt_edges[:-1] + mlt_edges[1:]) / 2
    mlat_edges = np.linspace(50, 90, number_of_mlat_cells + 1)
    mlat = (mlat_edges[:-1] + mlat_edges[1:]) / 2
    mlt_grid, mlat_grid = np.meshgrid(mlt, mlat, indexing="xy")
    mlt_edge_grid, mlat_edge_grid = np.meshgrid(mlt_edges, mlat_edges, indexing="xy")
    return mlt_grid, mlat_grid, mlt_edge_grid, mlat_edge_grid


def calculate_maps(
    kp,
    mlt_step=DEFAULT_MLT_STEP_HOURS,
    mlat_step=DEFAULT_PLOT_MLAT_STEP_DEGREES,
    collapse_mlat_step=DEFAULT_MLAT_STEP_DEGREES,
    magnetic_field=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
):
    """Evaluate full, collapsed, Robinson and Fang maps for one Kp level."""

    if not np.isfinite(magnetic_field) or magnetic_field <= 0:
        raise ValueError("magnetic_field must be a positive scalar in microtesla")

    mlt_grid, mlat_grid, mlt_edges, mlat_edges = regular_grid(
        mlt_step, mlat_step
    )
    full_energy, full_flux = zhang_paxton(kp, mlt_grid, mlat_grid)
    robinson_hall = hall(full_energy, full_flux)
    robinson_pedersen = ped(full_energy, full_flux)
    hall_pedersen_ratio = np.divide(
        robinson_hall,
        robinson_pedersen,
        out=np.full(robinson_hall.shape, np.nan, dtype=float),
        where=robinson_pedersen > 0,
    )
    fang = fang_2025_conductance(
        full_energy,
        full_flux,
        magnetic_field,
        low_energy_policy="reject",
    )
    fang_hall_pedersen_ratio = np.divide(
        fang["H"],
        fang["P"],
        out=np.full(fang["H"].shape, np.nan, dtype=float),
        where=fang["P"] > 0,
    )

    mlt = mlt_grid[0]
    collapsed = collapse_zhang_paxton(
        np.full(mlt.shape, kp),
        mlt,
        lower_mlat=50,
        upper_mlat=90,
        latitude_step=collapse_mlat_step,
    )
    collapsed_valid = ~collapsed["empty"]

    # Maximum local energy over the same contiguous Q-selected interval used
    # by every collapsed statistic. This remains a plotting diagnostic rather
    # than a new collapse or lookup-table field.
    collapse_latitude, _ = regular_latitude_grid(
        50, 90, collapse_mlat_step
    )
    collapsed_energy_profile, _ = zhang_paxton(
        np.full((mlt.size, 1), kp),
        mlt[:, None],
        collapse_latitude[None, :],
    )
    selected = (
        collapsed_valid[:, None]
        & (collapse_latitude[None, :] >= collapsed["selected_lower_mlat"][:, None])
        & (collapse_latitude[None, :] < collapsed["selected_upper_mlat"][:, None])
        & np.isfinite(collapsed_energy_profile)
    )
    maximum_energy = np.max(
        np.where(selected, collapsed_energy_profile, -np.inf), axis=1
    )
    maximum_energy = np.where(collapsed_valid, maximum_energy, np.nan)

    maps = {
        "full_energy": np.asarray(full_energy, dtype=float),
        "full_flux": np.asarray(full_flux, dtype=float),
        "robinson_hall": np.asarray(robinson_hall, dtype=float),
        "robinson_pedersen": np.asarray(robinson_pedersen, dtype=float),
        "hall_pedersen_ratio": hall_pedersen_ratio,
        "fang_hall": np.asarray(fang["H"], dtype=float),
        "fang_pedersen": np.asarray(fang["P"], dtype=float),
        "fang_hall_pedersen_ratio": fang_hall_pedersen_ratio,
    }
    for name in (
        "area_mean_energy",
        "q_weighted_energy",
        "conductance_effective_energy",
    ):
        profile = np.where(collapsed_valid, collapsed[name], np.nan)
        maps[name] = np.broadcast_to(profile[None, :], mlat_grid.shape)
    maps["maximum_energy"] = np.broadcast_to(
        maximum_energy[None, :], mlat_grid.shape
    )
    return mlat_edges, mlt_edges, maps


#%% Figure construction

def finite_range(values):
    """Return the finite minimum and maximum, expanding a constant range."""

    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise ValueError("plot field contains no finite values")
    lower = float(finite.min())
    upper = float(finite.max())
    if np.isclose(lower, upper):
        upper = lower + max(abs(lower), 1.0) * 1e-6
    return lower, upper


def plot_panel(
    figure, axis, mlat_edges, mlt_edges, values, title, units, color_range
):
    """Draw one polar model panel and its colorbar."""

    polar_axis = pp(axis, minlat=50)
    edge_shaped_values = np.pad(values, ((0, 1), (0, 1)), mode="edge")
    plotted = polar_axis.plotimg(
        mlat_edges,
        mlt_edges,
        edge_shaped_values,
        corr=False,
        cmap="viridis",
        crange=color_range,
    )
    polar_axis.writeLTlabels(fontsize=8)
    polar_axis.writeLATlabels(
        lt=3,
        lats=[50, 60, 70, 80],
        color="black",
        backgroundcolor="white",
        fontsize=7,
    )
    axis.set_title(title, pad=14)
    colorbar = figure.colorbar(plotted, ax=axis, pad=0.04, shrink=0.82)
    colorbar.set_label(units)


def make_figure(
    kp,
    mlt_step=DEFAULT_MLT_STEP_HOURS,
    mlat_step=DEFAULT_PLOT_MLAT_STEP_DEGREES,
    collapse_mlat_step=DEFAULT_MLAT_STEP_DEGREES,
    magnetic_field=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
):
    """Create the 12-panel Zhang--Paxton comparison for one Kp level."""

    mlat_edges, mlt_edges, maps = calculate_maps(
        kp, mlt_step, mlat_step, collapse_mlat_step, magnetic_field
    )
    energy_values = np.concatenate([
        maps[name].ravel()
        for name, _, _, scale_group in PANELS
        if scale_group == "energy"
    ])
    color_ranges = {
        "energy": finite_range(energy_values),
        "flux": finite_range(maps["full_flux"]),
        "conductance": finite_range(
            np.concatenate([
                maps["robinson_hall"].ravel(),
                maps["robinson_pedersen"].ravel(),
                maps["fang_hall"].ravel(),
                maps["fang_pedersen"].ravel(),
            ])
        ),
        "ratio": finite_range(np.concatenate([
            maps["hall_pedersen_ratio"].ravel(),
            maps["fang_hall_pedersen_ratio"].ravel(),
        ])),
    }

    figure, axes = plt.subplots(3, 4, figsize=(20, 15), constrained_layout=True)
    for axis, (name, title, units, scale_group) in zip(axes.flat, PANELS):
        plot_panel(
            figure,
            axis,
            mlat_edges,
            mlt_edges,
            maps[name],
            title,
            units,
            color_ranges[scale_group],
        )
    for axis in axes.flat[len(PANELS):]:
        axis.set_axis_off()
    figure.suptitle(
        f"Zhang–Paxton models: Kp = {kp}\n"
        f"Fang B(150 km) = {magnetic_field:g} μT; "
        "Fang unavailable outside 1 ≤ E ≤ 20 keV",
        fontsize=16,
    )
    return figure


def write_figures(
    output=DEFAULT_OUTPUT,
    kp_values=KP_VALUES,
    dpi=200,
    mlt_step=DEFAULT_MLT_STEP_HOURS,
    mlat_step=DEFAULT_PLOT_MLAT_STEP_DEGREES,
    collapse_mlat_step=DEFAULT_MLAT_STEP_DEGREES,
    magnetic_field=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
):
    """Write one 12-panel PNG for each requested integer Kp."""

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    written = []
    for kp in kp_values:
        figure = make_figure(
            kp, mlt_step, mlat_step, collapse_mlat_step, magnetic_field
        )
        path = output / f"zp_models_kp_{kp}.png"
        figure.savefig(path, dpi=dpi, bbox_inches="tight")
        plt.close(figure)
        written.append(path)
    return written


#%% Command-line entry point

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--kp", type=int, nargs="+", choices=KP_VALUES, default=KP_VALUES)
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--mlt-step", type=float, default=DEFAULT_MLT_STEP_HOURS)
    parser.add_argument("--mlat-step", type=float, default=DEFAULT_PLOT_MLAT_STEP_DEGREES)
    parser.add_argument(
        "--collapse-mlat-step", type=float, default=DEFAULT_MLAT_STEP_DEGREES
    )
    parser.add_argument(
        "--magnetic-field",
        type=float,
        default=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
        help="uniform Fang magnetic-field magnitude at 150 km [microtesla]",
    )
    args = parser.parse_args()

    for path in write_figures(
        output=args.output,
        kp_values=args.kp,
        dpi=args.dpi,
        mlt_step=args.mlt_step,
        mlat_step=args.mlat_step,
        collapse_mlat_step=args.collapse_mlat_step,
        magnetic_field=args.magnetic_field,
    ):
        print(path)


if __name__ == "__main__":
    main()
