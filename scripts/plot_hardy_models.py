"""Plot the Hardy and Zhang--Paxton models and their latitude reductions.

One ten-panel polar figure is written for each integer Kp from 0 through 6.
Magnetic latitude is radial and magnetic local time is azimuthal in every
panel. The collapsed models have no latitude dependence, so their one value
per MLT is repeated across latitude for display.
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
    collapse_hardy_robinson_effective,
    collapse_zhang_paxton,
    hardy_conductance,
    hardy_electron_precipitation,
    hardy_robinson_effective_precipitation,
    zhang_paxton,
)


# polplot enables TeX globally on import. These figures do not require a TeX
# installation, and disabling it makes the script portable to compute nodes.
plt.rcParams["text.usetex"] = False
plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]


#%% Plotting defaults

REPOSITORY = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = REPOSITORY / "figures/hardy_models"
KP_VALUES = tuple(range(7))
DEFAULT_MLT_STEP_HOURS = 0.1
DEFAULT_MLAT_STEP_DEGREES = 0.25
EFFECTIVE_ENERGY_MAX_KEV = 25.0

PANELS = (
    ("hall", "Hall conductance", "S"),
    ("pedersen", "Pedersen conductance", "S"),
    ("energy_flux", "Hardy energy flux", r"keV cm$^{-2}$ s$^{-1}$ sr$^{-1}$"),
    ("number_flux", "Hardy number flux", r"electrons cm$^{-2}$ s$^{-1}$ sr$^{-1}$"),
    ("mean_energy", "Hardy mean energy\n(energy flux / number flux)", "keV"),
    ("effective_energy", "Robinson-effective mean energy", "keV"),
    ("effective_energy_flux", "Robinson-effective flux", r"mW m$^{-2}$"),
    ("collapsed_energy", "Collapsed effective mean energy", "keV"),
    ("zhang_paxton_energy", "Zhang–Paxton full mean energy", "keV"),
    ("collapsed_zhang_paxton_energy", "Zhang–Paxton collapsed mean energy", "keV"),
)


#%% Model grid and calculations

def regular_grid(mlt_step=DEFAULT_MLT_STEP_HOURS, mlat_step=DEFAULT_MLAT_STEP_DEGREES):
    """Return a regular 50--90 degree MLAT and 0--24 hour MLT grid."""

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


def calculate_maps(kp, mlt_step=DEFAULT_MLT_STEP_HOURS, mlat_step=DEFAULT_MLAT_STEP_DEGREES):
    """Evaluate all ten displayed fields for one Kp level."""

    mlt_grid, mlat_grid, mlt_edges, mlat_edges = regular_grid(mlt_step, mlat_step)

    conductance = hardy_conductance(kp, mlt_grid, mlat_grid)
    precipitation = hardy_electron_precipitation(kp, mlt_grid, mlat_grid)
    effective = hardy_robinson_effective_precipitation(kp, mlt_grid, mlat_grid)

    mean_energy = precipitation["energy_flux"] / precipitation["number_flux"]
    effective_energy = np.where(effective["valid"], effective["effective_energy"], np.nan)
    effective_flux = np.where(effective["valid"], effective["effective_energy_flux"], np.nan)

    mlt = mlt_grid[0]
    collapsed = collapse_hardy_robinson_effective(np.full(mlt.shape, kp), mlt)
    collapsed_energy = np.where(
        collapsed["valid"], collapsed["representative_energy"], np.nan
    )
    collapsed_energy = np.broadcast_to(collapsed_energy[None, :], mlat_grid.shape)

    zhang_paxton_energy, _ = zhang_paxton(kp, mlt_grid, mlat_grid)
    collapsed_zhang_paxton = collapse_zhang_paxton(np.full(mlt.shape, kp), mlt)
    collapsed_zhang_paxton_energy = np.broadcast_to(
        collapsed_zhang_paxton["representative_energy"][None, :], mlat_grid.shape
    )

    maps = {
        "hall": conductance["hall"],
        "pedersen": conductance["pedersen"],
        "energy_flux": precipitation["energy_flux"],
        "number_flux": precipitation["number_flux"],
        "mean_energy": mean_energy,
        "effective_energy": effective_energy,
        "effective_energy_flux": effective_flux,
        "collapsed_energy": collapsed_energy,
        "zhang_paxton_energy": zhang_paxton_energy,
        "collapsed_zhang_paxton_energy": collapsed_zhang_paxton_energy,
    }
    return mlat_edges, mlt_edges, maps


#%% Figure construction

def plot_panel(figure, axis, mlat_edges, mlt_edges, values, title, units):
    """Draw one polar model panel and its independently scaled colorbar."""

    polar_axis = pp(axis, minlat=50)
    edge_shaped_values = np.pad(values, ((0, 1), (0, 1)), mode="edge")
    plotted = polar_axis.plotimg(
        mlat_edges, mlt_edges, edge_shaped_values, corr=False, cmap="viridis"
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


def make_figure(kp, mlt_step=DEFAULT_MLT_STEP_HOURS, mlat_step=DEFAULT_MLAT_STEP_DEGREES):
    """Create the ten-panel model comparison for one Kp level."""

    mlat_edges, mlt_edges, maps = calculate_maps(kp, mlt_step, mlat_step)
    figure, axes = plt.subplots(3, 4, figsize=(20, 15), constrained_layout=True)

    for axis, (name, title, units) in zip(axes.flat, PANELS):
        values = maps[name]
        if name == "effective_energy":
            values = np.minimum(values, EFFECTIVE_ENERGY_MAX_KEV)
            title += f"\n(display capped at {EFFECTIVE_ENERGY_MAX_KEV:g} keV)"
        plot_panel(
            figure, axis, mlat_edges, mlt_edges, values, title, units
        )

    for axis in axes.flat[len(PANELS):]:
        axis.set_axis_off()

    figure.suptitle(f"Hardy and Zhang–Paxton models: Kp = {kp}", fontsize=16)
    return figure


def write_figures(output=DEFAULT_OUTPUT, kp_values=KP_VALUES, dpi=200,
                  mlt_step=DEFAULT_MLT_STEP_HOURS,
                  mlat_step=DEFAULT_MLAT_STEP_DEGREES):
    """Write one PNG containing all ten model panels for each requested Kp."""

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)

    written = []
    for kp in kp_values:
        figure = make_figure(kp, mlt_step, mlat_step)
        path = output / f"hardy_models_kp_{kp}.png"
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
    parser.add_argument("--mlat-step", type=float, default=DEFAULT_MLAT_STEP_DEGREES)
    args = parser.parse_args()

    for path in write_figures(
        output=args.output,
        kp_values=args.kp,
        dpi=args.dpi,
        mlt_step=args.mlt_step,
        mlat_step=args.mlat_step,
    ):
        print(path)


if __name__ == "__main__":
    main()
