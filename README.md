# icPhysics

`icPhysics` is the lightweight scientific layer shared by `icBuilder` and
`icAnalyzer`. It provides precipitation and ionospheric-conductance models as
NumPy-based calculations without image processing, coordinate conversion,
file-product orchestration, or machine-learning dependencies.

The package is intended for research use. Model domains, units, validity
flags, and uncertainty assumptions are part of each calculation's scientific
contract.

## Installation

Python 3.10 or newer is required. Install the local checkout in editable mode:

```bash
python -m pip install -e .
```

The runtime dependencies are NumPy and SciPy.

## Quick start

Calculate Robinson Hall and Pedersen conductance from characteristic electron
energy `E0` in keV and energy flux `Fe` in mW m^-2:

```python
from icphysics import hall, ped

sigma_h = hall(E0, Fe)
sigma_p = ped(E0, Fe)
```

Evaluate the Zhang--Paxton precipitation model directly on caller-supplied
Kp, magnetic local time, and magnetic latitude arrays:

```python
from icphysics import zhang_paxton

mean_energy, energy_flux = zhang_paxton(kp, mlt, mlat)
```

Inputs generally follow NumPy broadcasting rules. Public dictionary-returning
APIs include validity and diagnostic fields where their scientific domains or
uncertainty semantics require them.

## Public API at a glance

| Area | Main functions |
| --- | --- |
| Robinson conductance | `ped`, `hall`, `peduncertainty`, `halluncertainty`, `robinson_conductance`, `robinson_effective_precipitation` |
| IMAGE correction and retrieval | `proton_correct_images`, `precipitation_from_ratio` |
| Zhang--Paxton | `zhang_paxton`, `collapse_zhang_paxton`, `collapsed_zhang_paxton_q_weighted`, `precipitation_from_collapsed_zhang_paxton` |
| Hardy ion precipitation | `hardy_ion_precipitation`, `collapsed_hardy_ion_energy_flux_weighted` |
| Hardy electron precipitation | `hardy_electron_precipitation`, `precipitation_from_hardy` |
| Hardy native conductance | `hardy_conductance`, `hardy_robinson_effective_precipitation`, `collapse_hardy_robinson_effective`, `collapsed_hardy_robinson_effective_energy` |
| IMAGE with Hardy effective energy | `precipitation_from_hardy_effective`, `precipitation_from_collapsed_hardy_effective` |
| Electron spectrum conductance | `conductance_from_spectrum`, `conductance_from_differential_number_flux` |
| Fang electron conductance | `fang_2025_conductance`, `fang_2025_conductance_uncertainty` |
| Galand--Richmond proton conductance | `galand_richmond_proton_conductance` |

The package also exports model provenance, supported-domain, and numerical
policy constants. Consult function docstrings and focused tests for current
signatures, return fields, units, and boundary behavior.

## Scientific boundary

`icPhysics` owns shared numerical physics, including published coefficient
transcriptions and grid-independent model evaluation. Consumers remain
responsible for:

- coordinate conversion and the choice of magnetic coordinate system;
- authoritative Kp acquisition and time matching;
- IMAGE background removal and other image processing;
- atmospheric and magnetic-field model evaluation;
- orbit discovery, product grids, file I/O, and provenance serialization;
- model selection, ensemble construction, and data assimilation.

Zhang--Paxton calculations are evaluated directly on consumer coordinates;
the package contains no fixed-grid lookup product. Conductance contributions
from electrons, protons, and solar EUV remain scientifically distinct unless
a caller combines them explicitly.

## Development

Run the complete test suite from the repository root:

```bash
PYTHONPATH=src pytest -q
```

The tests include published coefficient checks, independent equation
comparisons, numerical regression values, broadcasting, model-domain behavior,
and uncertainty propagation.

## License

Licensed under the MIT License.
