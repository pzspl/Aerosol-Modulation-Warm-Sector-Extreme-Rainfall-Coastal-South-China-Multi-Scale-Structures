# Diagnostic Methods and Reproducibility Conventions

This document defines processing conventions that materially affect the
generated figure data. Values below reproduce the supplied analysis workflow;
they are not intended to imply that the same settings are universally valid.

## Column hydrometeor mass

For each hydrometeor mixing-ratio field `q`, maintained direct-WRF scripts
calculate the column quantity `sum(q * dp / g)` using `P_HYD`, `P_TOP`, and
`g = 9.81 m s-2` (Figure 3 and Figure 8) or `g = 9.8 m s-2` (Figure 6, matching
the supplied implementation). The included species are cloud water, rain,
ice, snow, and graupel.

Figure 6 follows a historical endpoint convention: the top and bottom mixing
ratio levels are set to zero before vertical summation. This is a discrete
integration choice, not a missing-value rule or a physical boundary condition.
It is controlled by `VERTICAL_ENDPOINT_TREATMENT` and emitted in the Figure 6
CSV. A sensitivity rerun should compare it with raw endpoint values.

## Scale separation

Figures 3 and 8 use an orthonormal two-dimensional DCT-II. Wavelength is
defined from the combined two-dimensional mode magnitude on a 1 km grid.
Figure 3 reports coefficient-space power for system (>150 km), intermediate
(50-150 km), and convective (<50 km) bands, plus the inverse-transformed
component mean.

Figure 8 inverse-transforms only the convective (<50 km) coefficients and
maps the squared reconstructed amplitude. The historical `PSD` field name is
retained for figure continuity, but it is not a conventional frequency-domain
power spectral density. Transform type, grid spacing, and cutoff are written
to the CSV.

Figure 6 uses the supplied two-dimensional FFT radial-index bands: 0-6,
6-24, and 24-180. After inverse transformation it sets values below
2.0 kg m-2 to zero and averages the result over grid indices y=30:140 and
x=190:325. This amplitude floor is non-mass-conserving and is documented in
both code and the CSV; it is a reproduction setting rather than a physical
hydrometeor threshold.

## Rainfall and object diagnostics

Figure 2 computes model rain rate from a study-area spatial mean of 20-minute
rain-map increments, multiplied by 3 to express an hourly rate. Its station
series averages stations inside the stated latitude/longitude box and linearly
interpolates from hourly to 20-minute time steps. The corrected workflow does
not apply the former multiplicative adjustment: `OBSERVATION_ADJUSTMENT_FACTOR`
is retained as an explicit metadata field with value 1.0, and the observation
curve is the unadjusted station rainfall after spatial averaging/interpolation.

Figure 4 identifies eight-connected grid objects above 3 kg m-2. Objects are
then retained only when their area is at least 100 km2 and their maximum
same-snapshot rainfall is at least 5 mm. All three criteria are included in
the output rows.

Supplementary Figure 5 uses the maintained implementation in `tracking.py`.
For adjacent 20-minute frames, each candidate pair receives the explicit
score `0.50 I_overlap + 0.30 exp(-d/20 km) + 0.20 A_similarity`, where the
overlap is intensity-squared-weighted intersection-over-union, `d` is the
intensity-squared-weighted centroid distance, and `A_similarity` is the ratio
of the smaller to the larger object area. Pairs are eligible only when
`d <= 40 km` and score `>= 0.05`; global maximum-score assignment is solved
with a deterministic row/column tie break. In a split or merge, the branch
with the highest score remains the primary track, while other branches start
new tracks and are labeled `split_branch` or `merge_branch`. Tracks shorter
than three consecutive frames are excluded from lifetime/path summaries.

## Budget diagnostics

Budget arrays retain the producer's channel order. `diagnostics.py` explicitly
defines each derived term as a signed sum of those fixed channels and only
then converts 20-minute increments to hourly values. The signed algebra, not a
generic microphysics-scheme label, is the reproducible definition. These
expressions must not be reused with an array whose channel order differs.

For Supplementary Figure 6, zero-valued cells in the released cloud-diagnostic
arrays are treated as an out-of-region mask sentinel. They are excluded from
regional temporal means. This does not assert that physical zero values are
invalid; a different archive encoding requires changing this policy. The CSV
records `zero_value_policy`.

## Rain-budget closure audit

For each exported rain-budget time series, closure is evaluated with the signed
equation `C = P - (Rgen + Rloss + Radv + Rstorage)`, where `P` is surface
precipitation and the four right-hand terms use the same sign convention as
Figures 5 and 9. The audit reports the signed residual, mean absolute residual,
RMSE, and maximum absolute residual. Because a relative error against an
individual term becomes unstable when that term is small or changes sign, the
primary scale-free check is the symmetric magnitude-normalized error
`E_norm = |C| / (|P| + |Rgen| + |Rloss| + |Radv| + |Rstorage|)`.

The audit also reports Pearson correlation, Spearman rank correlation, and
Willmott's agreement index between `P` and the reconstructed budget sum. The
first two test time evolution and ordering; the agreement index tests both
pattern and magnitude without selecting a small single-term denominator. Run
`python scripts/check_rain_budget_closure.py` to regenerate the time-resolved
and stage-summary CSVs in `data/processed/`. Then run
`python scripts/plot_rain_budget_closure.py` to visualize precipitation versus
the reconstructed budget sum, the signed residual, and `E_norm` for the
study-area and representative-core audits.
