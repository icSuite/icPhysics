# Decision Log

## 2026-12-04 — Remove fixed-grid Zhang--Paxton lookup infrastructure

**Confirmed by the user:** 46-by-46 products are dead and 184-by-184 is the
only product grid. icPhysics will not retain 36-by-36 or 46-by-46 compatibility
and will not replace them with a 184-by-184 lookup table.

**Boundary:** icPhysics owns grid-independent Zhang--Paxton model and collapse
calculations. Consumers supply their current grid coordinates and own product
grid identities. The old tables, coordinate template, loader, generator,
export script, public grid IDs, and lookup-backed precipitation wrapper are
removed.

## 2026-12-04 — Consolidate Zhang--Paxton into icPhysics

**Confirmed by the user:** icPhysics owns the published Zhang--Paxton (2008)
model and coefficient transcription alongside its existing collapse, lookup,
and IMAGE-specific retrieval layers. Consumers import the base model from
icPhysics; the standalone `ZhangPaxton2008` package is no longer a runtime
dependency.

**Rationale:** published precipitation and conductance models already live in
the shared physics package. Keeping the base model here gives icBuilder and
icAnalyzer one model boundary while preserving separate modules for the
published equations, derived collapse, lookup, and IMAGE retrieval. Exact
coefficient and output parity with the standalone implementation is required.
This decision supersedes the 2026-08-10 decision to retain the standalone
package as model authority.

## 2026-11-04 — Accept prepared angularly integrated FAST spectra

**Confirmed by the user:** implement the FAST angularly integrated spectrum
conductance plan. The public API accepts prepared differential number flux and
instrument channel widths, performs no additional angular integration, and
uses the same legacy Rees machinery as the existing DMSP-facing interface.

**Implementation choices:** one private per-channel-number-flux core owns the
shared scientific calculation. The established directional-energy-flux API
retains its midpoint widths and `pi` conversion exactly. A public generic
inverse Robinson function owns the conductance-equivalent algebra; Hardy adds
its background and 0.5-keV validity policy only after that inverse. FAST data
access, loss-cone construction, mapping, coordinates and products remain in
icBuilder.

## 2026-11-02 — Implement Fang 2025 as an optional conductance API

**Confirmed by the user:** implement the approved Fang 2025 conductance plan
using the supplied article. The shared API now evaluates the published
electron-impact Hall/Pedersen equations from prepared average energy, energy
flux and 150-km field magnitude. The 1-keV operational floor remains explicit,
values above 20 keV remain unavailable, and Robinson/default consumers remain
unchanged pending comparison.

**Implementation choices:** keep nominal and first-order uncertainty in
separate public functions; propagate energy--flux covariance and shared-input
P/H covariance analytically; expose a strict lower-energy rejection policy for
the domain-only cohort; flag first-order uncertainty that straddles the 1-keV
floor. Coordinate conversion, IGRF, I/O and consumer orchestration stay out of
icPhysics.

## 2026-11-02 — Plan Fang 2025 as the modern electron-conductance alternative

**Confirmed by the user:** Add a documented icPhysics implementation plan for
Fang's 2025 Maxwellian electron Hall/Pedersen parameterization. icBuilder will
supply IGRF magnitude at 150 km. Positive cZP energies below 1 keV will use an
explicit 1-keV operational floor with a preserved clipping flag; values above
20 keV will not be silently clipped or extrapolated. Validation must retain a
domain-only cohort alongside the operational result.

**Boundary:** This checkpoint records the design only. It does not implement
the equations, calculate IGRF, alter Robinson, or change a production default.

## 2026-11-02 — Retain three Zhang--Paxton collapse definitions

**Confirmed by the user:** implement and compare spherical-area mean,
spherical-area-times-Q mean, and Robinson-conductance-equivalent MLAT
collapses, each over the existing contiguous Q > 0.05 mW m-2 interval within
50--90 degrees MLAT. Integrate all three into lookup generation without
running the generator.

**Implementation choices:** define each dE0 as structural MLAT spread discarded
by its own collapse, not coefficient or predictive uncertainty. The area and
Q-weighted methods use matching weighted RMS deviation about their means. The
conductance-equivalent method area-averages local Robinson Hall/Pedersen,
inverse-Robinson recovers effective E0/Q, and uses area-times-sqrt(Q)-weighted
RMS local-E0 deviation about E0 effective. Preserve historical collapsed field
names and loader selection as exact area-mean aliases while adding explicit,
unambiguous variant names.

## 2026-11-02 — Keep Zhang--Paxton collapse within 50--90 degrees MLAT

**Confirmed by the user:** 50 degrees MLAT is the hard equatorward limit for
the Zhang--Paxton collapse. Do not evaluate the empirical model below its
validated high-latitude domain merely to close the flux-threshold interval.
The interrupted 20-degree experiment and lookup regeneration were discarded;
the existing fixed-grid lookup remains unchanged.

## 2026-10-30 — Collapse Hardy effective energy through conductances

**Confirmed by the user:** add an MLAT-collapsed version of the preferred
Hardy Robinson-effective energy model for IMAGE use.

**Implementation choices:** choose the contiguous locally valid interval
around the Pedersen-conductance peak, spherical-area average Hall and Pedersen
there, and invert that pair. Do not average local effective energies, apply a
flux threshold, bridge invalid gaps, or extrapolate at the latitude limits.
Expose full selection/boundary diagnostics and a cached periodic-MLT energy
evaluator. Retain the existing full-spectrum collapse unchanged as a separate
diagnostic in its consumer repository.

## 2026-10-30 — Add conductance-consistent Hardy effective precipitation

**Confirmed by the user:** use inverse Robinson on the native Hardy Hall and
Pedersen conductance fits as the preferred Hardy electron-energy model for
conductance work. Retain the existing published full-spectrum Hardy energy and
flux API as a scientifically distinct product.

**Implementation choices:** expose raw effective energy/flux and an explicit
validity mask; reject Hardy's published conductance backgrounds and inverse
energies below the approximately 0.5-keV source cutoff without clipping raw
values. For fractional Kp, require all contributing integer endpoints to be
profile-based. Leave upper-energy and flux thresholds to consumers. Describe
the result as Robinson-effective rather than as the original cutoff moments.

## 2026-10-30 — Implement direct Hardy conductance fits

**Confirmed by the user:** implement the Hardy Hall and Pedersen conductance
model. The public `hardy_conductance(kp, mlt, mlat)` API evaluates the 1987
Tables 6--7 fits directly, rather than applying Robinson to Hardy's
full-spectrum mean energy. It returns auroral electron conductance only; solar
EUV and unsupported predictive uncertainty are excluded. Fractional Kp uses
linear interpolation of evaluated conductance as an explicit package convention.

Last reviewed: 2026-10-12

## 2026-10-12 — Integrate spectrum and measurement uncertainty into main

**Confirmed by the user:** merge feat/spectrum-conductance into main. Its
ancestry includes fix/measurement-uncertainty, so one fast-forward integrates
the measurement contract, spectrum conductance/uncertainty and optional Hardy
electron model. Fetched remote refs, clean worktree and 72 passing package
tests verified the integration. Retain existing feature branches and deploy
main on the server; no production-model selection or corpus rerun is implied.

## 2026-10-11 — Optional full spatial Hardy electron energy

**Confirmed by the user:** implement the optional Hardy electron mean-energy
model using the supplied functional paper and each pixel's MLAT, MLT and Kp.
Electron/proton choices remain independent; no default replacement requested.

**Implementation choices:** correct the Fourier phase to 24 h periodicity;
interpolate evaluated log10 flux for fractional Kp; expose the Northern 50–90°
source domain and Modified Apex approximation. Retain raw E0 and flag endpoint
WIC response evaluation. Propagate measurement errors conditional on fixed
Hardy energy, explicitly excluding prediction error. These conventions are
documented implementation choices, not newly confirmed scientific policies.
Broader particle/coordinate validation precedes production model selection.


## 2026-10-06 — Follow published DMSP NaN-error omission

**Confirmed by the user:** follow the published method and ignore NaN channel-
error terms. This supersedes our strict complete-channel-error policy and the
unselected reversion/low-count/moment alternatives. Retain the full nominal
spectrum, propagate available finite nonnegative errors with P/H covariance,
and save channel availability count plus separate uncertainty validity.
All-missing errors remain unavailable; supplied invalid errors and singular
propagation remain invalid. Missing terms are omitted, not a recovered noise
model. Source/method evidence and end-to-end checks are owned by icBuilder's
DMSP Spectrum Conductance Validation note.

## 2026-10-06 — Propagate spectral measurement errors analytically

**Confirmed by the user:** Implement first-order spectrum-error propagation
and verify against independent finite differences and small-error Monte Carlo.

**Implementation:** Extend conductance_from_spectrum with optional absolute
differential_energy_flux_std, retaining the original P/H-only result without
errors and unchanged nominal values when supplied. Return P_std, H_std,
PH_covariance and uncertainty_valid. Independent channel errors are explicit;
atmosphere/B/energies are fixed and no additional common calibration covariance
is added beyond components already present in supplied channel STD. Missing/
negative/nonfinite errors or a singular zero-ionization derivative invalidate
errors only. Preserve exact zero-error and nondepositing-channel limits.

The source DMSP method leaves low-count errors undefined; this numerical API
does not impute missing errors or implement a censored-count model. Production
source acquisition/quality/provenance and cohort selection remain in icBuilder.

## 2026-10-05 — Own the spectrum-to-conductance numerical calculation

**Confirmed by the user:** Translate the supplied IDL spectrum conductance
routine into icPhysics and use it in icBuilder's yearly DMSP processing.

**Boundary:** icPhysics accepts explicit energy/flux arrays, atmosphere
profiles and magnetic-field magnitude, returning electron P/H. Public-model
atmosphere generation, IGRF evaluation, coordinate mapping, particle-data
reading and yearly output remain outside this numerical package.

**Batched-profile extension:** Accept shared or broadcast batched neutral
profiles on a common altitude axis so per-measurement MSIS can be evaluated
by icBuilder without changing the numerical equations. Preserve the shared
profile fast path and validate batched results against individual profiles
and independent scalar calculations.

**Verification limit:** Synthetic supplied-atmosphere scalar parity is tested;
the original atmosphere is unavailable. Inherited angular and equilibrium
assumptions require physical validation before these estimates serve as
absolute reference conductances.

## 2026-09-20 — Make proton-correction uncertainty semantics explicit

**Decision:** Keep `legacy_add_poisson` as the backward-compatible default for
`proton_correct_images()` and add an explicit `measurement` mode for callers
whose supplied variance already contains detector counting noise.

**Rationale:** fuvpy Product-1 variance is full conditional measurement
variance. Adding image signal again double-counts noise and can create invalid
square roots for negative background-subtracted counts, while silently
changing the default would alter legacy callers.

## 2026-08-11 — Keep the Zhang--Paxton application layer in icPhysics

**Decision:** `ZhangPaxton2008` retains the published base equations.
icPhysics owns the collapse, uncertainty/sampling, lookup generation, bundled
lookup table, and loader. icBuilder will consume those interfaces instead of
retaining Zhang--Paxton code or data.

**Rationale:** This keeps the validated base model separate while avoiding an
application implementation split across ZhangPaxton2008, icPhysics, and
icBuilder.

## 2026-08-10 — Create a lightweight shared physics package

**Decision:** Use the dedicated `icPhysics` repository for numerical
precipitation and conductance routines shared by icBuilder and icAnalyzer.
Neither consumer depends on the other.

**Rationale:** icBuilder requires pipeline packages such as fuvpy that are not
needed in icAnalyzer. A direct icAnalyzer dependency on icBuilder would couple
the VAE environment to the complete data-production stack. Copying equations
would instead create scientific drift.

## 2026-08-10 — Keep project-specific orchestration outside icPhysics

**Decision:** Keep image processing, coordinate conversion, file products,
orbit execution, Kp acquisition and frame matching, and VAE workflows in their
own projects. icPhysics accepts prepared arrays and numerical model inputs.

**Rationale:** The shared unit is the scientific calculation, not the complete
workflow. A narrow boundary keeps dependencies small and makes numerical
equivalence testable.

## 2026-08-10 — Retain ZhangPaxton2008 as the model authority

**Decision:** Do not copy the published Zhang--Paxton implementation into
icPhysics. Depend on `ZhangPaxton2008` and add only shared higher-level collapse,
lookup, or sampling behavior where it belongs.

**Rationale:** The focused repository already owns transcription, validation,
figures, and publication provenance for that model.
