# Fang 2025 Conductance Implementation Plan

Status: implemented and numerically verified in icPhysics; consumer comparison pending
Last reviewed: 2026-11-02

## Objective

Add the fast electron-impact Hall and Pedersen conductance parameterization
from Fang (2025) to icPhysics as a modern alternative to Robinson et al.
(1987). The shared numerical function will consume prepared precipitation and
magnetic-field arrays. Coordinate conversion, IGRF evaluation, file products
and pipeline orchestration remain in icBuilder.

Source:

- Fang, X. (2025), *A New Fast Calculation Method for Pedersen and Hall
  Conductances From Maxwellian Electron Precipitation: Incorporating Magnetic
  Field Dependence*, JGR Space Physics, DOI `10.1029/2025JA033835`.
- Local paper:
  `literature/A_New_Fast_Calculation_Method_for_Pedersen_and_Hal.pdf`.

## Implementation checkpoint

`src/icphysics/fang_2025.py` implements the published equations and exports
`fang_2025_conductance()` plus the explicit companion
`fang_2025_conductance_uncertainty()`. The nominal result retains original and
evaluated energy, the calibrated-domain mask, the operational lower-floor
flag and a calculation-valid mask. `low_energy_policy="reject"` supplies a
strict domain-only alternative without changing the default operational
floor. Values above 20 keV are never evaluated.

The uncertainty companion propagates supplied energy, flux and 150-km field
standard deviations plus energy--flux covariance with analytical Jacobians.
It preserves P/H covariance, treats energy sensitivity below the floor as
zero, flags one-standard-deviation intervals straddling 1 keV, and leaves
nominal conductance intact when uncertainty is invalid. Nonzero flux
uncertainty at exactly zero nominal flux is rejected because the square-root
derivative is singular.

The Table 2--3 transcription was checked directly against the local PDF.
Independent literal equations, scalar checkpoints, broadcast and invalid-
input behavior, exact domain boundaries, representative field strengths,
finite-difference derivatives and a 100,000-draw small-error Monte Carlo test
pass. The complete package suite passes 121 tests. No IGRF calculation,
consumer integration, generated lookup, default change or production output
was performed.

## Published calculation

For Pedersen and Hall separately, implement Fang's equations 7--10:

```text
Sigma = sqrt(Q0) * S(E) * (B / B0) ** (-gamma(E))

gamma(E) = (g0 + g1*E + g2*E**2) / (1 + g3*E)

S(E) = (c0 + c1*E + c2*E**2 + c3*E**3)
       / (1 + c4*E + c5*E**2 + c6*E**3)
```

Inputs and output units are fixed by the publication:

- `E`: Maxwellian average electron energy in keV;
- `Q0`: incident electron energy flux in `erg cm-2 s-1`, numerically equal to
  `mW m-2`;
- `B`: magnetic-field magnitude at 150 km in microtesla;
- `B0 = 50 microtesla`;
- `Sigma_P` and `Sigma_H`: siemens.

Transcribe the coefficients independently from Tables 2 and 3:

| Quantity | Coefficients |
|---|---|
| `gamma_P` | `2.582618, 1.126099, 0.005476, 1.276113` |
| `gamma_H` | `7.075787, 6.946879, -0.014756, 6.201520` |
| `S_P` | `-3.107071, 11.393469, 0.185083, 0.000885, 0.944358, 0.261833, -0.000190` |
| `S_H` | `-0.310866, -0.348437, 3.159323, 0.001002, 0.165759, 0.225693, 0.000918` |

Do not silently substitute characteristic energy for average energy. For the
Maxwellian definition used by Fang, average energy is twice characteristic
energy. The scientific compatibility of Zhang--Paxton's reported mean energy
with Fang's Maxwellian average-energy input must remain explicit in consumers.

## Public numerical API

Add a small array function in a new module such as
`src/icphysics/fang_2025.py`:

```python
fang_2025_conductance(
    mean_energy,
    energy_flux,
    magnetic_field,
    *,
    low_energy_policy="clip",
)
```

The inputs use keV, mW m-2 and microtesla respectively. Scalars and broadcast
NumPy arrays are supported. Return an ordinary dictionary containing at least:

- `P`, `H` in siemens;
- `valid`: the operational calculation produced finite conductances;
- `within_model_domain`: original energy lies from 1 through 20 keV;
- `energy_clipped_low`: original energy is positive and below 1 keV;
- `input_energy`: unchanged caller input;
- `evaluated_energy`: energy actually passed to Fang's equations.

Export the function through `icphysics.__init__`. Do not change the Robinson
API or any consumer default as part of the numerical implementation.

## Energy-domain policy

Fang's supported average-energy range is 1--20 keV.

The operational policy selected for the IMAGE product is:

- `0 < E < 1 keV`: evaluate at 1 keV and set `energy_clipped_low=True`;
- `1 <= E <= 20 keV`: evaluate normally;
- `E <= 0`, `E > 20 keV`, or nonfinite E: return NaN conductances and
  `valid=False`;
- never silently clip above 20 keV.

The lower floor preserves global IMAGE coverage but is a boundary
approximation outside Fang's calibrated domain. Every consumer and saved
product must preserve the flag. Scientific validation must report both the
operational, floored result and the domain-only result that excludes clipped
samples.

Current detector lookup evidence for the flux-weighted collapsed
Zhang--Paxton energy (`E0_q_weighted`) is:

- 1.85% of all uniformly sampled lookup cells are below 1 keV;
- 22.26% at Kp 0 and 8.27% at Kp 1;
- none at integer Kp 2 or above;
- sub-1-keV values disappear above Kp 1.77;
- the minimum is 0.283 keV.

These lookup fractions are not the temporal occurrence fractions in IMAGE.

## Magnetic-field input

icPhysics must not evaluate IGRF or CHAOS. It accepts the prepared field
magnitude only.

icBuilder should use IGRF, matching Fang's derivation, and evaluate the field
magnitude at 150 km for every IMAGE location and time. The IMAGE conductance
grid may remain referenced to 110 or 130 km; Fang's 150-km field is an input
to a height-integrated conductance parameterization and does not redefine the
product grid altitude. Using `B` at 110 km should be retained only as a
labelled sensitivity test, not the nominal implementation.

Store enough provenance in the consumer product to identify:

- magnetic-field model and version;
- evaluation time and altitude;
- field units;
- Fang DOI/model identifier;
- lower-energy policy.

## Uncertainty and covariance

Implement the nominal equations first. Then add either a companion function
or optional keyword inputs for:

- mean-energy standard deviation;
- energy-flux standard deviation;
- magnetic-field standard deviation;
- energy--flux covariance.

Use analytical or independently checked finite-difference Jacobians for the
smooth 1--20-keV domain. Preserve the covariance term. Validate propagated
uncertainties against Monte Carlo draws.

The 1-keV floor is a nonlinear boundary. For sampling, apply the floor to each
positive draw before evaluating Fang. A first-order derivative evaluated
below the floor is zero with respect to energy and cannot represent draws that
cross 1 keV; therefore flag boundary-straddling uncertainty and prefer the
sampled distribution for publication analysis.

The collapsed Zhang--Paxton `dE0_q_weighted` is an MLAT structural spread, not
a predictive or measurement standard deviation. It may be propagated as a
labelled structural-sensitivity ensemble, but must not be presented as total
Fang or Zhang--Paxton uncertainty.

## Numerical behavior

- Broadcast all numerical inputs using NumPy.
- Preserve scalar output behavior consistent with existing icPhysics APIs.
- Treat masked or nonfinite inputs as unavailable.
- Require finite `Q0 >= 0`; zero flux returns exactly zero Hall and Pedersen
  conductance when E and B are otherwise valid.
- Require finite `B > 0`.
- Do not modify caller arrays.
- Keep all calculations in float64 internally.
- Do not introduce I/O, coordinate, IGRF, plotting or pipeline dependencies.

## Verification

Focused tests must cover:

1. independent transcription of every Table 2--3 coefficient;
2. hand-calculated scalar checkpoints from equations 7--10;
3. independent direct-equation parity over an E/Q/B grid;
4. scalar, vector and multidimensional broadcasting;
5. NaN, masked, negative and zero-flux behavior;
6. exact 1- and 20-keV boundaries;
7. positive sub-1-keV flooring, unchanged input energy and clipping flag;
8. rejection above 20 keV and at nonpositive energy;
9. magnetic-field scaling and separate Hall/Pedersen exponents;
10. southern/northern representative field strengths;
11. uncertainty and covariance derivatives against finite differences and
    Monte Carlo sampling;
12. no numerical changes to existing Robinson, spectrum, Hardy or
    Zhang--Paxton tests.

The paper supplies equations and coefficients but no reference software or
published numerical checkpoints. Tests must therefore use an independent
literal implementation rather than values generated by the production
function itself.

## Consumer integration and scientific comparison

After the shared numerical API passes its package tests:

1. icBuilder supplies historical IGRF magnitude at 150 km.
2. Add Fang alongside Robinson in the Paper 1 crossing comparison; do not
   replace Robinson immediately.
3. Use corrected-WIC energy flux and flux-weighted collapsed Zhang--Paxton
   mean energy for `IMAGE(cZP)+Fang`.
4. Compare Fang and Robinson against spectrum-derived DMSP Hall, Pedersen and
   H/P ratio at the same crossings.
5. Report separately:
   - all operational Fang estimates using the 1-keV floor;
   - Fang-domain-only estimates with `1 <= E <= 20 keV`;
   - the number and spatial/Kp/MLT distribution of floored samples.
6. Perform a labelled 110-km versus 150-km field sensitivity comparison.
7. Only select a production default after the empirical comparison and one
   representative Product-3 orbit smoke test pass.

## Acceptance criteria

- Published equations and coefficients are traceable to the local PDF.
- Units and average-versus-characteristic energy semantics are explicit.
- Operational clipping is visible in returned flags and product provenance.
- No value above 20 keV is silently extrapolated or clipped.
- IGRF/coordinate calculation remains outside icPhysics.
- Numerical tests include independent references and boundary cases.
- Existing physics APIs remain unchanged.
- Paper 1 reports both operational and Fang-domain-only performance.

## Out of scope

- generating magnetic-field maps inside icPhysics;
- changing the cZP collapse definition;
- treating cZP structural spread as predictive uncertainty;
- adding proton or solar-EUV conductance to Fang's electron contribution;
- changing Product 3 or Paper 1 defaults before validation;
- claiming validity for non-Maxwellian spectra or outside 1--20 keV.
