"""Compare Robinson and Fang conductance from Zhang--Paxton precipitation.

One 3-by-3 polar figure is written for every integer Kp from 0 through 9. Each
panel starts from the same full spatial Zhang--Paxton average-energy and
energy-flux fields. The first column applies Robinson and the second applies
Fang (2025). The third shows Fang minus Robinson. Rows contain Hall, Pedersen,
and Hall/Pedersen ratio. The ratio row contains only the two model values;
Hall and Pedersen differences use zero-centred scales.

Fang requires magnetic-field magnitude at 150 km. This diagnostic uses the
published 50-microtesla reference field by default; a different uniform field
can be supplied explicitly. It does not calculate a spatial or historical
field model. Mean energies outside the published 1--20-keV domain are
unavailable and therefore appear blank; this plot does not apply the optional
operational 1-keV floor.
"""

#%% Imports

from argparse import ArgumentParser
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from polplot import pp
from icphysics import fang_2025_conductance, hall, ped, zhang_paxton


# polplot enables TeX and Verdana globally on import. These figures require
# neither, and disabling them makes rendering portable to compute nodes.
plt.rcParams["text.usetex"] = False
plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]


#%% Plotting defaults

REPOSITORY = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = REPOSITORY / "figures/zhang_paxton_conductance"
KP_VALUES = tuple(range(10))
DEFAULT_MLT_STEP_HOURS = 0.1
DEFAULT_MLAT_STEP_DEGREES = 0.25
DEFAULT_MAGNETIC_FIELD_MICROTESLA = 50.0

PANELS = (
    (
        "robinson_hall", "Zhang–Paxton → Robinson Hall",
        "hall", "viridis", "S"
    ),
    (
        "fang_hall",
        "Zhang–Paxton → Fang Hall",
        "hall",
        "viridis",
        "S",
    ),
    (
        "hall_difference",
        "Hall difference\n(Fang − Robinson)",
        "hall_difference",
        "RdBu_r",
        "S",
    ),
    (
        "robinson_pedersen",
        "Zhang–Paxton → Robinson Pedersen",
        "pedersen",
        "viridis",
        "S",
    ),
    (
        "fang_pedersen",
        "Zhang–Paxton → Fang Pedersen",
        "pedersen",
        "viridis",
        "S",
    ),
    (
        "pedersen_difference",
        "Pedersen difference\n(Fang − Robinson)",
        "pedersen_difference",
        "RdBu_r",
        "S",
    ),
    (
        "robinson_ratio",
        "Robinson Hall / Pedersen",
        "ratio",
        "viridis",
        "1",
    ),
    (
        "fang_ratio",
        "Fang Hall / Pedersen",
        "ratio",
        "viridis",
        "1",
    ),
)


#%% Model grid and calculations

def regular_grid(
    mlt_step=DEFAULT_MLT_STEP_HOURS,
    mlat_step=DEFAULT_MLAT_STEP_DEGREES,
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
    mlt_edge_grid, mlat_edge_grid = np.meshgrid(
        mlt_edges, mlat_edges, indexing="xy"
    )
    return mlt_grid, mlat_grid, mlt_edge_grid, mlat_edge_grid


def calculate_maps(
    kp,
    mlt_step=DEFAULT_MLT_STEP_HOURS,
    mlat_step=DEFAULT_MLAT_STEP_DEGREES,
    magnetic_field=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
):
    """Convert one full Zhang--Paxton map with Robinson and Fang."""

    if not np.isfinite(magnetic_field) or magnetic_field <= 0:
        raise ValueError("magnetic_field must be a positive scalar in microtesla")

    mlt_grid, mlat_grid, mlt_edges, mlat_edges = regular_grid(
        mlt_step, mlat_step
    )

    zhang_paxton_energy, zhang_paxton_flux = zhang_paxton(
        kp, mlt_grid, mlat_grid
    )
    fang = fang_2025_conductance(
        zhang_paxton_energy,
        zhang_paxton_flux,
        magnetic_field,
        low_energy_policy="reject",
    )

    robinson_hall = np.asarray(
        hall(zhang_paxton_energy, zhang_paxton_flux), dtype=np.float64
    )
    robinson_pedersen = np.asarray(
        ped(zhang_paxton_energy, zhang_paxton_flux), dtype=np.float64
    )
    fang_hall = np.asarray(fang["H"], dtype=np.float64)
    fang_pedersen = np.asarray(fang["P"], dtype=np.float64)
    robinson_ratio = np.divide(
        robinson_hall,
        robinson_pedersen,
        out=np.full(robinson_hall.shape, np.nan, dtype=np.float64),
        where=robinson_pedersen > 0,
    )
    fang_ratio = np.divide(
        fang_hall,
        fang_pedersen,
        out=np.full(fang_hall.shape, np.nan, dtype=np.float64),
        where=fang_pedersen > 0,
    )

    maps = {
        "robinson_hall": robinson_hall,
        "fang_hall": fang_hall,
        "hall_difference": fang_hall - robinson_hall,
        "robinson_pedersen": robinson_pedersen,
        "fang_pedersen": fang_pedersen,
        "pedersen_difference": fang_pedersen - robinson_pedersen,
        "robinson_ratio": robinson_ratio,
        "fang_ratio": fang_ratio,
    }
    return mlat_edges, mlt_edges, maps


#%% Figure construction

def finite_range(values):
    """Return the finite range, expanding a constant field if necessary."""

    values = np.asarray(values, dtype=np.float64)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise ValueError("plot field contains no finite values")
    lower = float(finite.min())
    upper = float(finite.max())
    if np.isclose(lower, upper):
        upper = lower + max(abs(lower), 1.0) * 1e-6
    return lower, upper


def symmetric_range(values):
    """Return a zero-centred finite range for a signed difference field."""

    values = np.asarray(values, dtype=np.float64)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        raise ValueError("difference field contains no finite values")
    limit = float(np.max(np.abs(finite)))
    if np.isclose(limit, 0):
        limit = 1e-6
    return -limit, limit


def plot_panel(
    figure, axis, mlat_edges, mlt_edges, values, title, color_range, cmap,
    units
):
    """Draw one polar conductance panel and its colorbar."""

    polar_axis = pp(axis, minlat=50)
    edge_shaped_values = np.pad(values, ((0, 1), (0, 1)), mode="edge")
    plotted = polar_axis.plotimg(
        mlat_edges,
        mlt_edges,
        edge_shaped_values,
        corr=False,
        cmap=cmap,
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
    mlat_step=DEFAULT_MLAT_STEP_DEGREES,
    magnetic_field=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
):
    """Create the nine-panel conductance comparison for one Kp level."""

    mlat_edges, mlt_edges, maps = calculate_maps(
        kp, mlt_step, mlat_step, magnetic_field
    )
    color_ranges = {
        "hall": finite_range(np.concatenate([
            maps["robinson_hall"].ravel(),
            maps["fang_hall"].ravel(),
        ])),
        "pedersen": finite_range(np.concatenate([
            maps["robinson_pedersen"].ravel(),
            maps["fang_pedersen"].ravel(),
        ])),
        "hall_difference": symmetric_range(maps["hall_difference"]),
        "pedersen_difference": symmetric_range(maps["pedersen_difference"]),
        "ratio": finite_range(np.concatenate([
            maps["robinson_ratio"].ravel(),
            maps["fang_ratio"].ravel(),
        ])),
    }

    figure, axes = plt.subplots(
        3, 3, figsize=(16, 15), constrained_layout=True
    )
    for axis, (name, title, scale_group, cmap, units) in zip(axes.flat, PANELS):
        plot_panel(
            figure,
            axis,
            mlat_edges,
            mlt_edges,
            maps[name],
            title,
            color_ranges[scale_group],
            cmap,
            units,
        )
    for axis in axes.flat[len(PANELS):]:
        axis.set_axis_off()
    figure.suptitle(
        f"Zhang–Paxton conductance conversion: Kp = {kp}\n"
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
    mlat_step=DEFAULT_MLAT_STEP_DEGREES,
    magnetic_field=DEFAULT_MAGNETIC_FIELD_MICROTESLA,
):
    """Write one eight-panel comparison PNG for each requested integer Kp."""

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    written = []
    for kp in kp_values:
        figure = make_figure(kp, mlt_step, mlat_step, magnetic_field)
        path = output / f"zp_robinson_fang_conductance_kp_{kp}.png"
        figure.savefig(path, dpi=dpi, bbox_inches="tight")
        plt.close(figure)
        written.append(path)
    return written


#%% Command-line entry point

def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=DEFAULT_OUTPUT
    )
    parser.add_argument(
        "--kp", type=int, nargs="+", choices=KP_VALUES, default=KP_VALUES
    )
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument(
        "--mlt-step", type=float, default=DEFAULT_MLT_STEP_HOURS
    )
    parser.add_argument(
        "--mlat-step", type=float, default=DEFAULT_MLAT_STEP_DEGREES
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
        magnetic_field=args.magnetic_field,
    ):
        print(path)


if __name__ == "__main__":
    main()
