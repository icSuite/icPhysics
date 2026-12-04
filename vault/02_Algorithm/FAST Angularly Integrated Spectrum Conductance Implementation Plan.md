# FAST Angularly Integrated Spectrum Conductance Implementation Plan

Last reviewed: 2026-11-04

Status: implemented and verified 2026-11-04; consumer-side icBuilder work is
still pending.

Implementation evidence: both public spectrum interfaces share one
per-channel-number-flux Rees core; the legacy API is unchanged in frozen
ordinary, batched, descending and uncertainty comparisons; the new interface
uses caller widths without an angular factor; and the generic public Robinson
inverse is used by both Hardy effective paths. The complete suite passes 138
tests. Maximum frozen legacy and synthetic old/new P/H differences are zero.
The 31-by-29 Robinson round-trip grid has maximum absolute errors 8.53e-14 keV
and 1.25e-12 mW m-2.

## Objective

Extend icPhysics so that an icBuilder FAST workflow can:

1. pass a prepared, pitch-angle-integrated incident electron spectrum into the
   existing legacy Rees conductance calculation without applying an additional
   angular factor;
2. obtain Hall and Pedersen conductance from that full spectrum; and
3. convert those conductances into Robinson-equivalent electron mean energy
   and energy flux through a public, generic inverse-Robinson function.

The existing DMSP-facing `conductance_from_spectrum` calculation must remain
numerically unchanged. This is an additive API extension and a controlled
internal refactor, not a revision of the established DMSP calculation.

## Definition of done

The work is complete when:

- icPhysics exposes a public conductance function for differential number flux
  that has already been integrated over pitch angle and projected onto the
  atmospheric loss surface;
- the function accepts caller-supplied energy-bin widths and does not multiply
  the input by `np.pi`;
- the existing `conductance_from_spectrum` results, uncertainty outputs, masks,
  and validation behaviour are unchanged to floating-point precision;
- icPhysics exposes a public inverse-Robinson function that returns effective
  energy, effective energy flux, and an invertibility flag;
- the Hardy effective-precipitation implementation uses the public inverse but
  produces exactly the same results as before;
- the required regression, equivalence, boundary, and uncertainty tests pass;
- no FAST file reading, coordinate conversion, orbit logic, or product I/O is
  introduced into icPhysics; and
- the implementation agent returns the numerical verification evidence listed
  below and updates the icPhysics project handoff.

## Why a new spectrum input is required

The current public function is:

```python
conductance_from_spectrum(
    energy_keV,
    differential_energy_flux,
    magnetic_field_nt,
    atmosphere,
    *,
    altitude_samples=500,
    differential_energy_flux_std=None
)
```

Its flux input has units
`erg cm^-2 s^-1 eV^-1 sr^-1`. The function infers bin widths from the energy
centres and converts the directional differential energy flux to per-channel
number flux using an internal `np.pi` angular factor.

The planned FAST processor instead prepares an Earthward incident spectrum by:

- selecting the atmospheric loss cone;
- integrating over pitch angle with the appropriate solid-angle and
  `cos(alpha)` projection;
- mapping the precipitating flux to the chosen atmospheric shell; and
- retaining the instrument-supplied channel widths.

That result is an angularly integrated differential number flux in
`cm^-2 s^-1 eV^-1`, with no steradian in the denominator. Passing it to the
current function would be dimensionally wrong and would apply the angular
integration twice.

The new API must therefore start from the prepared differential number flux
and must not decide how pitch angles, loss cones, field-line mapping, or
Earthward/backscatter populations are handled. Those are icBuilder concerns.

## Fixed scientific choices

These choices are part of this implementation and should not be reinterpreted
by the implementation agent:

- The first FAST conductance calculation uses the existing legacy Rees
  deposition and conductivity machinery for direct comparability with the
  DMSP-derived conductances.
- The new input represents a prepared incident spectrum, already integrated
  over pitch angle. icPhysics must not apply `np.pi` or any other angular
  integration factor.
- The caller supplies energy-bin widths in eV. FAST provides channel-width
  information, and midpoint widths inferred from channel centres are not an
  adequate substitute for this API.
- The full available spectrum is used when calculating the full-spectrum
  conductance. A 0.5-keV threshold belongs to a separate, thresholded moment
  product and must not be embedded in the conductance API.
- The resulting effective energy and flux are Robinson-equivalent parameters:
  they reproduce the spectrum-derived Hall and Pedersen conductances under the
  Robinson equations. They are not direct spectral moments.
- The generic inverse-Robinson calculation must not clip effective energy,
  inject background precipitation, or impose the Hardy-specific 0.5-keV
  validity rule.
- Uncertainty in the effective Robinson parameters is out of scope for this
  first implementation. The spectrum conductance uncertainty path is in scope.

## Required change 1: shared per-channel number-flux core

Refactor `src/icphysics/spectrum.py` so the expensive scientific calculation
has one private core whose spectrum input is per-channel electron number flux.
A suitable internal shape is:

```python
_conductance_from_channel_number_flux(
    energy_keV,
    number_flux,
    magnetic_field_nt,
    atmosphere,
    *,
    altitude_samples=500,
    number_flux_std=None,
    uncertainty_channel_reported=None
)
```

The exact private signature may differ if a simpler structure preserves the
current behaviour more clearly. What matters is that both public interfaces
perform only their own unit/bin conversion and then use exactly the same Rees
deposition, ionization, conductivity, height integration, and uncertainty
machinery.

Do not change:

- the 70--295 km log-spaced altitude grid;
- the Rees range or deposition equations;
- atmosphere interpolation or validation;
- the constant magnetic-field-with-altitude assumption;
- recombination, collision, gyrofrequency, or conductivity equations;
- endpoint handling in the height integral;
- existing missing-data semantics;
- existing uncertainty propagation assumptions; or
- output key names and dtypes of the existing public function.

### Existing public API

Keep `conductance_from_spectrum` public with the same signature and documented
units. It must continue to:

1. infer midpoint bin widths from channel centres;
2. multiply directional differential energy flux by `np.pi`;
3. convert energy flux to number flux using the existing constants; and
4. propagate directional flux uncertainty exactly as it does now.

Its values must not drift because of the internal refactor.

### New public API

Add this public function to `src/icphysics/spectrum.py`:

```python
conductance_from_differential_number_flux(
    energy_keV,
    differential_number_flux,
    energy_bin_width_ev,
    magnetic_field_nt,
    atmosphere,
    *,
    altitude_samples=500,
    differential_number_flux_std=None
)
```

Required semantics:

- `energy_keV` is a positive, finite, strictly monotonic 1D channel-centre
  array with at least two channels.
- `energy_bin_width_ev` is a positive, finite 1D array with one width per
  energy channel.
- `differential_number_flux` has final axis matching the channel axis and units
  `cm^-2 s^-1 eV^-1`.
- The flux is already angularly integrated and projected. There is no
  `sr^-1`, and the function must not multiply it by `np.pi`.
- Per-channel number flux is simply
  `differential_number_flux * energy_bin_width_ev`.
- Leading spectrum, atmosphere, and magnetic-field dimensions follow the same
  broadcasting rules as the existing function.
- Descending energy order is accepted. When reversing it, reverse energy,
  widths, flux, and uncertainty together.
- Any nonfinite or negative science channel invalidates the complete spectrum,
  as in the existing API. Zero flux is valid.
- Invalid bin widths are input-definition errors and raise `ValueError`.
- `differential_number_flux_std`, when supplied, is an absolute one-standard-
  deviation error in the same differential-number-flux units.
- The uncertainty outputs and interpretation match the existing function:
  `P_std`, `H_std`, `PH_covariance`, `uncertainty_valid`, and
  `uncertainty_channel_count`.
- Missing uncertainty channels remain omitted from the variance sum, negative
  or infinite reported uncertainty invalidates the complete uncertainty
  result, and the nominal P/H values remain available.
- The returned nominal keys remain `P` and `H`, in siemens.

For this first version, the energy and width arrays remain shared 1D arrays.
If FAST changes energy tables between records, icBuilder must group records by
identical energy table or call the function separately. Do not complicate the
shared physics API with record-dependent 2D energy grids in this change.

### Conversion identity used for verification

For a directional differential energy flux `F_E` in the units accepted by the
existing API, define an equivalent angularly integrated differential number
flux:

```python
j_N = F_E * np.pi * 6.242e11 / (energy_keV * 1000.0)
```

Here `j_N` has units `cm^-2 s^-1 eV^-1`. If the new function receives the same
bin widths that the old function infers, both public functions must return the
same P and H to floating-point precision. The same identity applies to the
absolute standard deviations.

This equivalence test is essential: it detects an omitted or duplicated energy
conversion, bin width, or angular factor.

## Required change 2: public generic inverse Robinson calculation

The inverse algebra already exists privately in
`src/icphysics/hardy_conductance.py` as `_inverse_robinson_conductance`. Move
the generic operation to `src/icphysics/robinson.py` and expose it publicly as:

```python
robinson_effective_precipitation(
    hall_conductance,
    pedersen_conductance
)
```

It must accept broadcast-compatible scalar or NumPy array inputs and return:

```python
{
    "effective_energy": effective_energy_keV,
    "effective_energy_flux": effective_energy_flux_mW_m2,
    "invertible": boolean_array
}
```

Use the existing algebra without scientific modification:

```python
effective_energy = (
    hall_conductance / (0.45 * pedersen_conductance)
) ** (1.0 / 0.85)

effective_energy_flux = (
    pedersen_conductance
    * (16.0 + effective_energy**2)
    / (40.0 * effective_energy)
) ** 2
```

Required validity behaviour:

- a sample is invertible only when H and P are finite and strictly positive;
- noninvertible samples return NaN for both effective quantities and `False`
  in `invertible`;
- masked inputs are treated as unavailable;
- no energy clipping or model-specific background is applied;
- extreme but finite positive H/P ratios are returned as calculated; and
- ordinary scalar inputs may return zero-dimensional NumPy values, consistent
  with the package's existing array-oriented APIs.

Update `hardy_robinson_effective_precipitation` to call this public function.
After inversion it must retain all current Hardy-specific behaviour, including
background handling, support limits, and the 0.5-keV validity rule. Existing
Hardy outputs and metadata must remain exactly unchanged.

Do not duplicate the inverse equations in both files after this change.

## Public exports

Update `src/icphysics/__init__.py` to export:

```python
conductance_from_differential_number_flux
robinson_effective_precipitation
```

Do not remove or rename any current public export.

## File-by-file scope

Expected implementation files:

- `src/icphysics/spectrum.py`
  - extract the shared private per-channel-number-flux calculation;
  - preserve the existing public wrapper;
  - add the new differential-number-flux wrapper.
- `src/icphysics/robinson.py`
  - add the public generic inverse.
- `src/icphysics/hardy_conductance.py`
  - replace the private duplicate inversion with the public generic function;
  - preserve Hardy-specific post-processing.
- `src/icphysics/__init__.py`
  - expose both new public functions.
- `tests/test_spectrum.py`
  - add nominal validation and old/new equivalence cases.
- `tests/test_spectrum_uncertainty.py`
  - add uncertainty equivalence and missing/error-channel cases.
- `tests/test_robinson.py`
  - add inverse round-trip and invalid-input tests.
- `tests/test_hardy_conductance.py`
  - retain or strengthen exact parity tests around the Hardy refactor.

Avoid new modules unless separating the shared spectrum core materially
improves clarity. No data or lookup files are required.

## Required tests

### Frozen existing-spectrum regression

Before refactoring, record representative outputs from
`conductance_from_spectrum` for:

- one ordinary spectrum;
- a batched spectrum with broadcast atmosphere and magnetic field;
- descending channel order; and
- nominal uncertainty, including covariance and channel count.

After refactoring, require equality at a tolerance tight enough to demonstrate
only harmless floating-point rearrangement. Ideally the output is bitwise
unchanged. Include all nominal and uncertainty result fields.

### Old/new interface equivalence

Construct directional differential energy flux, calculate its midpoint widths
using the established rule, and transform it to `j_N` using the conversion
identity above. Assert that the old and new interfaces agree for:

- scalar and batched spectra;
- shared and batched atmospheres;
- ascending and descending energy order;
- P and H;
- P/H standard deviations and covariance; and
- zero but valid reported uncertainty.

Also test a supplied-width case where the widths deliberately differ from the
old midpoint-inferred widths. The new result should follow the supplied widths,
showing that the API does not silently recompute them.

### New spectrum API boundaries

Cover at least:

- zero flux;
- a negative science-flux channel;
- NaN and masked science channels;
- a negative, zero, NaN, or wrong-length bin width;
- a negative or infinite uncertainty channel;
- partially missing uncertainty channels;
- all-missing uncertainty;
- invalid magnetic field;
- broadcasting failures; and
- the existing singular zero-ionization uncertainty case.

### Robinson inverse round trip

For a grid covering scientifically relevant positive energy and energy flux:

1. calculate H and P with `hall` and `ped`;
2. invert them with `robinson_effective_precipitation`; and
3. require recovery of the original energy and energy flux to numerical
   precision.

Also test scalar/array broadcasting, masks, NaN, zero, negative conductance,
and extreme finite positive H/P ratios. Verify that invalid inputs are flagged
rather than clipped.

### Hardy parity

Capture the existing `hardy_robinson_effective_precipitation` result fields for
representative Kp, MLT, and MLAT values, including background, boundary,
interpolated-Kp, masked, and invalid cases. Require exact or effectively exact
parity after routing it through the public inverse.

## Numerical verification to report

The implementation agent must report:

1. the full icPhysics test command and final pass count;
2. the maximum absolute and relative difference in the frozen
   `conductance_from_spectrum` regression;
3. the maximum P/H absolute and relative difference in the synthetic old/new
   interface equivalence test;
4. the maximum error in the Robinson forward/inverse round trip;
5. confirmation that Hardy effective outputs did not change;
6. `git diff --check` result;
7. the exact public function signatures implemented; and
8. the complete list of files changed.

If existing output changes beyond floating-point roundoff, stop and explain
the discrepancy rather than updating expected values.

## Recommended implementation sequence

1. Inspect the current tests and freeze the existing output before refactoring.
2. Extract the per-channel-number-flux core without adding the new public API.
3. Run the spectrum and uncertainty tests and prove the old API is unchanged.
4. Add `conductance_from_differential_number_flux` and its unit/equivalence
   tests.
5. Add `robinson_effective_precipitation` and its round-trip tests.
6. Route the Hardy effective model through the public inverse and prove parity.
7. Export the two functions and run the full suite.
8. Update icPhysics `vault/01_Project/Current State.md` and
   `vault/01_Project/Handoff - Latest.md` with the verified API, tests, and any
   residual limitations.

## Explicitly out of scope

Do not add any of the following to icPhysics as part of this task:

- FAST CDF discovery, downloading, or parsing;
- pitch-angle bin construction or loss-cone integration;
- Earthward/backscatter population selection;
- field-line mapping or magnetic-coordinate conversion;
- ApexPy, SSCWeb, IRBEM, or orbit logic;
- the decision between 120 km and 130 km mapping shells;
- FAST product schemas or NetCDF writing;
- acceleration-region classification;
- energy-threshold moment calculations;
- Fang or GLOW conductance alternatives;
- changes to the current DMSP angular assumption;
- uncertainty inversion from H/P to effective energy and flux; or
- generation or modification of model lookup tables.

Those belong either to the icBuilder FAST implementation or to a later,
separately specified physics extension.

## Consumer-side contract for icBuilder

This section is context for the implementation agent; it does not authorize
changes in icBuilder.

icBuilder will prepare, for each FAST record or group sharing an energy table:

- channel energy centres in keV;
- instrument-supplied channel widths in eV;
- mapped, Earthward, loss-cone-integrated differential number flux in
  `cm^-2 s^-1 eV^-1`;
- its optional absolute standard deviation;
- magnetic-field magnitude in nT; and
- a caller-supplied atmospheric profile.

It will then call `conductance_from_differential_number_flux`, store the full-
spectrum H/P result, and pass H/P to
`robinson_effective_precipitation`. The effective values will be stored beside,
not in place of, the direct full-spectrum and thresholded spectral moments.
