# Hardy Electron Model

Last reviewed: 2026-11-02
Status: Optional precipitation, direct conductance, Robinson-effective and collapsed-effective APIs implemented and independently checked.

## Sources and energy definition

Hardy, Gussenhoven and Holeman (1985), DOI 10.1029/JA090iA05p04229,
printed p. 4231: mean energy is integral energy flux / integral number flux.
Hardy et al. (1987), DOI 10.1029/JA092iA11p12275, printed pp. 12284–12285:
equations 4–5 and tables 4–5 give the electron functional representation.
User-supplied PDFs are archived in sibling icBuilder `literature/`:
`hardy_et_al_1985_A_statistical_model_of_auroral_electron_precipitation.pdf`
and `hardy_et_al_1987_Statistical_and_functional_representations.pdf`.

Number flux units: electrons cm^-2 s^-1 sr^-1. Energy flux units:
keV cm^-2 s^-1 sr^-1. Their ratio is mean energy in keV. Measurements span
50eV–20keV, but the published full-spectrum integrals extrapolate to 100 keV.
The 1987 conductivity fits instead use moments above 661 eV; applying Robinson
to this full-spectrum mean energy does not reproduce Hardy's conductivity fits.

## Equations and explicit conventions

Each flux has364 coefficients:7 Kp states x13 Fourier terms x4 Epstein
parameters(r,h0,S1,S2). Coefficient axes are Kp, constant/cos1..6/sin1..6,
parameter. This differs from the six-parameter ion model.

For x=latitude-h0 and q=-S1/S2, equation 4 is evaluated as:

```text
log10(flux) = r + S1*x + (S2-S1)*[ln(1+q*exp(x)) - ln(1+q)]
```

`logaddexp` avoids overflow in the transition. Valid slopes require S1>0,
S2<0. Below-profile backgrounds use log10 floors 6 equatorward and 7 poleward
of h0 for both number and energy flux, as stated in the paper.

The harmonic phase is n*pi*MLT/12. Printed equation 5 omits pi; the correction
is inferred from the required 24 h Fourier periodicity and is documented in
code and provenance. The electron paper does not specify fractional-Kp treatment:
we interpolate completed log10 fluxes after floors, clipping finite Kp 0–6.
The highest source group is Kp>=6-. This is an implementation convention.

## API and package boundary

`hardy_electron_precipitation(kp, mlt, mlat)` broadcasts inputs and returns
number_flux, energy_flux, mean_energy. MLT wraps 24 h. Northern corrected
geomagnetic latitude 50–90° is supported; outside-domain, nonfinite or masked
inputs return NaN. There is no hemisphere reflection or coordinate conversion.
icBuilder's Modified Apex 130 km approximation is recorded by that consumer.

`precipitation_from_hardy(wic_corrected, dwic_corrected, kp, mlt, mlat)`
retains raw Hardy E0 and uses corrected WIC / WIC response(E0) for event Fe.
Nonpositive corrected WIC is unavailable. Response endpoints hold outside
0.2–25keV; signed int8 flag codes are -1 unavailable, 0 within, 1 below, 2 above.
Missing/invalid measurement STD preserves nominal outputs but makes dFe
unavailable. dE0=0 and covariance=0 express fixed-energy conditional
measurement propagation, excluding Hardy prediction error.

No I/O, Kp acquisition, coordinate dependencies, IMAGE processing or particle
calibration were added. The existing ion evaluator remains separate.

## Verification and limits

All 728 table scalars were visually checked against independent PDF renders.
One energy coefficient at zero-based [2, 4, 2] was corrected to +0.0582433 during
the audit. Independent scalar reconstruction over10,175 points agrees within
2.66e-14 (number), 3.06e-14 (energy), 4.33e-14 (mean) relative. Memory optimization
retains only 4 parameters per pixel; an independent 10,000-point recheck
agrees within 8.44e-15 relative. A 1024 × 1024 numerical grid took~1.69 s locally.

Full package suite 72 passes, including boundaries, periodicity, fractional Kp,
broadcast/masked inputs, reference values and WIC response/error semantics.
Sibling builder completed a real 122-frame orbit through detector and CS
products and added an uncalibrated Hardy particle-comparison option.

These are numerical/integration gates. Spatial empirical validation,
corrected-geomagnetic versus Modified Apex sensitivity, out-of-response-domain
behavior and predictive uncertainty remain open. No default model changed.

## Direct Hardy Hall and Pedersen conductance

`hardy_conductance(kp, mlt, mlat)` implements the paper's independent Tables
6--7 linear-conductance Epstein--Fourier fits. It returns auroral-electron Hall
and Pedersen conductance in siemens and is scientifically distinct from applying
Robinson to the full-spectrum mean energy above. Solar-EUV conductance and
predictive model uncertainty are excluded.

The evaluator uses equation 4 with the same stable log transition and
`n*pi*MLT/12` Fourier normalization as the electron evaluator. The published
background rules are 0 S equatorward and 0.55 S poleward of each fitted peak.
Inputs use northern corrected geomagnetic latitude 50--90 degrees; MLT wraps,
finite Kp clips 0--6, and invalid/masked inputs return NaN. Fractional Kp
linearly interpolates the evaluated conductances. That interpolation is an
explicit package convention because the source publishes integer-Kp states.

All 728 coefficients were checked against the supplied PDF and the established
local independent transcription. A separate scalar equation implementation
agrees over all seven Kp states, six MLT sectors and five latitudes. Published
midnight/noon source-map maxima are reproduced within the expected difference
between the functional fit and smoothed binned maps. The full package suite has
83 passing tests, and a built wheel contains both coefficient tables.

## Robinson-effective Hardy precipitation

`hardy_robinson_effective_precipitation(kp, mlt, mlat)` evaluates the native
Hardy conductance model and applies the exact inverse Robinson relations:

```text
E_effective = [Hall / (0.45 Pedersen)]^(1/0.85)
Q_effective = [Pedersen (16 + E_effective^2) / (40 E_effective)]^2
```

Energy is in keV and energy flux is in mW m-2. Reapplying Robinson exactly
recovers both native conductances wherever the result is valid. The inverse is
useful as a conductance-consistent Hardy energy model, but it is not the
published full-spectrum energy or a reconstruction of the unpublished moments
after Hardy's approximately 500-eV cutoff. Independent smoothing and fitting
of Hall and Pedersen further prevent that interpretation.

The evaluator retains raw inverse values for diagnostics wherever both
conductances are positive and finite. Validity additionally requires energy
>=0.5 keV and rejects locations where either conductance was replaced by the
published 0-S equatorward or 0.55-S poleward background. Background use is
tracked at the clipping operation. Fractional Kp is conservative: every
integer endpoint with nonzero interpolation weight must come from the fitted
profile for both conductances. The shared physics API deliberately adds no
upper-energy or energy-flux threshold; consumers own those analysis choices.

Confirmed 2026-11-02: the plotting grid (0.1-hour MLT, 0.25-degree MLAT
cell centres) exposes near-zero Pedersen fits with finite Hall conductance
at every integer Kp. The inverse diverges as Pedersen approaches zero; these
cells can still pass `valid` just before background clipping. Median valid
energies are 3.39--4.78 keV across Kp, whereas maxima are 5.10e3--1.20e6 keV.
Only 1--16 cells per Kp exceed 1000 keV out of 9615--17367 valid cells.
For example, Kp 4, MLT 14.15, MLAT 61.125 gives Hall 1.89212 S and
Pedersen 2.86367e-5 S, hence 1.19841e6 keV. The adjacent equatorward
cell has Pedersen clipped to zero. Reapplying Robinson recovers the original
conductances: this is a singular ratio of independently fitted profiles,
not a keV/eV conversion error. `valid` does not guarantee a physically
plausible precipitation energy. Linear plot autoscaling is dominated by
these isolated spikes. The user subsequently selected a 25-keV display cap
for this panel in `plot_hardy_models.py`; the scientific API retains raw
energies and its existing validity policy.
The existing collapsed model remains 1.99--20.51 keV on a 7-Kp by
48-MLT check because it inverts averaged conductances rather than averaging
the divergent local energies.

## Collapsed Robinson-effective Hardy energy

`collapse_hardy_robinson_effective(kp, mlt)` evaluates the local effective
model at 0.01-degree MLAT cell centres from 50 to 90 degrees by default. It
locates the maximum Pedersen conductance among locally valid cells and selects
only the contiguous valid interval containing that peak. Consequently, gaps
caused by a background, noninvertible conductance or sub-0.5-keV local inverse
separate rather than join latitude regions.

Hall and Pedersen conductance are each averaged with exact spherical strip
weights proportional to `sin(latitude_upper)-sin(latitude_lower)`. The
representative energy and flux are the inverse Robinson solution of those two
collapsed conductances. Local energies are never averaged. This causes the
Hall/Pedersen ratio of strong-conductance cells to control the result and makes
the collapse robust to extreme effective-energy values beside fitted-profile
boundaries. No upper-energy or flux selection is introduced.

The diagnostic API returns the representative pair, collapsed conductances,
peak and selected MLAT limits, selected relative area/cell count and explicit
valid, empty and sampling-boundary flags. Restricted grids expose contact with
their equatorward or poleward limit; they do not extrapolate. The convenience
`collapsed_hardy_robinson_effective_energy()` caches profiles sampled every
0.05 MLT hour by default and interpolates periodically across 0/24 MLT. The
0.01-degree and 0.05-hour defaults follow the established consumer collapse
resolution and are explicit API parameters.
