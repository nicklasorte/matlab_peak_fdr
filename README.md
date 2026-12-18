# matlab_peak_fdr

MATLAB functions for average and peak frequency dependent rejection (FDR) of
pulsed radar interference. `fdr_ifire_rev3` ports the average and peak
interference rejection loss (IRL) method of the IFIRE C# library: curves in
dB per decade of frequency offset, section-by-section integration, and peak
IRL for unmodulated pulse and linear FM chirp transmitters. Its peak FDR
follows the source papers where IFIRE departs from them (see
[Versions](#versions)).

Use it when the interferer is pulsed and the analysis needs FDR for peak
power (PFDR), or to compare against Rec. ITU-R SM.337 average FDR.

## Quick start

```matlab
setup_peak_fdr_rev1();

tx_f = [-20 -2 -1.2 -1 0 1 1.2 2 20];    % emission curve offsets (MHz), two-sided
tx_a = [ 60 20    3  0 0 0   3 20 60];   % attenuation below peak (dB, positive)
rx_f = [-8 -0.8 -0.5 -0.4 0 0.4 0.5 0.8 8];
rx_a = [70   20    3    0 0   0   3  20 70];

o = fdr_ifire_rev3(tx_f, tx_a, rx_f, rx_a, (-30:30)', ...
    waveform="radar", pulse_width_us=10, prf_pps=1000);

o.avg_irl_db     % average FDR (dB) at each separation
o.peak_irl_db    % peak FDR (dB) at each separation
o.otr_db         % average on-tune rejection (dB)
```

`examples/example_peak_fdr_rev1.m` runs both waveforms and plots the
curves.

## Inputs

| Argument | Meaning |
| --- | --- |
| `tx_f_mhz`, `tx_att_db` | Emission curve: offsets (MHz) in any order, two-sided, with a 0 MHz point and points on both sides; attenuation below the peak (dB, 0 or more) |
| `rx_f_mhz`, `rx_att_db` | Selectivity curve, same rules |
| `delta_f_mhz` | Separations (MHz), signed: **transmitter tuned frequency minus receiver tuned frequency**. Curve offsets are frequency minus tuned frequency, and the selectivity curve is read at f + Δf, as in IFIRE. Positive Δf puts the receiver below the transmitter. |

Curve set-up follows IFIRE. When each side of a curve falls monotonically
toward 0 MHz, the function adds the 0 dB points (extrapolated from the two
innermost sloped points on each side) and the 3 dB points (interpolated in
dB per decade, or extrapolated with the roll-offs). A curve that isn't
monotone needs an explicit 3 dB point; a curve with no 3 dB bandwidth is an
error. The 3 dB bandwidths set the energy split used for peak FDR. Neither curve has a noise floor: past
its last point each curve keeps falling at its roll-off, so FDR keeps
growing with separation. To model a floor, add the floor points to the
curve yourself.

| Name-value option | Default | Meaning |
| --- | --- | --- |
| `waveform` | `"none"` | `"none"` (average only; peak equals average), `"radar"` (unmodulated pulse), or `"chirp"` (linear FM) |
| `pulse_width_us` | `NaN` | Pulse width (µs); required for `radar` and `chirp` |
| `prf_pps` | `NaN` | Pulse repetition frequency (pulses per second); required for `radar` and `chirp` |
| `chirp_shift_mhz` | `0` | Chirp frequency shift (MHz); 0 or less uses the emission 3 dB bandwidth |
| `spectral_bound` | `false` | `true` halves the on-tune energy in the peak formulas (chirp only when Br·τ > 1), as IFIRE does; use it only to reproduce rev2 and the C# tool |
| `rise_time_us`, `fall_time_us` | `pulse_width_us/10` | Pulse rise and fall times (µs), for the chirp energy ratio; δ = 2·rise·fall/(rise + fall) |
| `tx_rolloff_db_dec`, `rx_rolloff_db_dec` | outer two points | `[left right]` roll-offs (dB per decade, above 0) past the curve ends; default is the slope of the two outermost points on each side, at most 120 dB per decade |

## Output fields

| Field | Meaning |
| --- | --- |
| `delta_f_mhz` | The separations, as given (column) |
| `avg_irl_db` | Average FDR (dB) |
| `peak_irl_db` | Peak FDR (dB), floored at 0 dB |
| `otr_db` | Average FDR at 0 MHz (on-tune rejection, dB) |
| `on_energy`, `off_energy` | Linear on-tune and off-tune energy split at each separation |
| `tx_bw3_mhz`, `rx_bw3_mhz` | 3 dB bandwidths (MHz) |
| `tx_norm_power_db` | Emission curve power, integrated one decade past each end (dB) |
| `duty_cycle_in_db` | Input duty cycle, 10·log10(pulse width (µs) × PRF / 10⁶) (dB); 0 for `"none"` |
| `tx_rolloff_db_dec`, `rx_rolloff_db_dec` | Roll-offs used |

FDR is a positive loss in dB. Subtract it from the co-channel interference:
I = P + G − L − FDR(Δf). Use peak FDR with peak transmit power.

## Errors

Errors use the `fdr337:` prefix:

- `fdr337:ifireCurve`: a curve has too few points, a repeated offset, no
  0 MHz point, points on one side only, a negative attenuation, a roll-off
  that isn't above 0, or no 3 dB bandwidth.
- `fdr337:ifireWaveform`: `radar` or `chirp` without a positive pulse width
  and PRF, with a chirp shift that isn't finite, or with a rise or fall
  time that isn't above 0 and finite.

## Versions

| Function | Status |
| --- | --- |
| `fdr_ifire_rev3` | Current. Use this one. Same as rev2 except for peak FDR: the chirp on-tune energy is halved only when `spectral_bound` is true, `spectral_bound` defaults to `false`, and `rise_time_us`/`fall_time_us` are options. Against a time-domain simulation, off-tune peak FDR is −2.6 to +2.3 dB from the simulated value (rev2: up to +5.3 dB). See `reviews/paper-check/2026-12-18-paper-check.md`. |
| `fdr_ifire_rev2` | Superseded. Kept unchanged to reproduce the C# tool (`fdr_ifire_rev3(..., spectral_bound=true)` gives the same results). Its peak FDR is 1 to 5 dB too high off tune: 2 to 5 dB for chirp, 1 to 3 dB for unmodulated pulses with Br·τ ≥ 10. |
| `fdr_ifire_rev1` | Superseded. Kept unchanged so earlier results can be reproduced. Its help text states the sign of Δf backwards, it doesn't add 0 dB points to curves without a flat passband, and it returns NaN for a 10 dB/decade segment. See `reviews/red-team/2026-12-15-peak-fdr.md`. |

## Speed

`fdr_ifire_rev3` (like rev2) integrates every section of every separation in one
vectorized pass. On 601 separations with 9-point curves it runs in about
0.01 s, 6 to 8 times faster than `fdr_ifire_rev1`. Curves whose points next
to 0 MHz aren't flat take a per-separation path, which is slower but gives
the same result.

## Method

`docs/METHOD.md` describes the curve model, the integration, the peak rules,
what isn't ported, and how the tests check the code.

## Tests

```matlab
run_all_tests
```

`tests/test_fdr_ifire_rev3.m` checks rev3's peak FDR changes: that it
reproduces rev2 with `spectral_bound=true`, the chirp formula without
halving, the rise and fall time rule, and peak FDR against a time-domain
simulation (`reviews/paper-check/check_vs_pfdrsim.m`).
`tests/test_fdr_ifire_rev2.m` checks the average FDR against an independent
`integral()` oracle of the same curve model, a flat-top bandwidth ratio,
symmetry, the energy split, closed forms for the radar and chirp peak rules,
the 0 dB point insertion, the 10 dB/decade limit, the sign of Δf, the errors,
and that rev2 matches rev1 where rev2's fixes don't apply.
`tests/test_fdr_ifire_rev1.m` keeps rev1's tests. Test curves are synthetic.

## Requirements

MATLAB R2025b, base MATLAB only. No toolboxes.

## Related

[FDR_itu_337](https://github.com/nicklasorte/FDR_itu_337) computes
Rec. ITU-R SM.337 average FDR. For the same curves the two average results
agree closely; peak FDR is only here.
