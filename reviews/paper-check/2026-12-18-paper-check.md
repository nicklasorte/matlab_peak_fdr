# Check of fdr_ifire_rev2 against the source papers

Date: December 18, 2026. Code checked: `src/fdr_ifire_rev2.m` at commit
`69957a8`.

## Status

Fixed in `fdr_ifire_rev3` (F1, F2, F6), December 18, 2026. Off tune,
leaving out spectral dips and the 0.7·Br transition points, rev3 peak FDR
is −2.6 to +2.3 dB from the simulation. F3, F4, F5, and F7 are
documented and left as they are. `check_vs_pfdrsim` now prints rev2 and
rev3 errors side by side.

| Finding | rev3 |
| --- | --- |
| F1 chirp halving | Halves only when `spectral_bound` is true. Off tune: −0.5 to +2.3 dB (rev2: +1.9 to +5.3 dB) |
| F2 radar default | `spectral_bound` defaults to false. Br·τ ≥ 10, Δf ≥ Br: −0.9 to −0.5 dB (rev2: +1.3 to +2.5 dB) |
| F6 rise time | `rise_time_us` and `fall_time_us` options; δ = 2·δr·δf/(δr + δf) |

## Summary

The port follows the published average and peak FDR equations, with two
exceptions that IFIRE adds. Both exceptions make the peak FDR higher
(more rejection, so less predicted interference) than a time-domain
simulation shows:

- **The chirp branch halves the on-tune energy whenever Br·τ > 1**
  (lines 179–181). No source paper does this. Against simulation, chirp
  peak FDR is 1.6 to 5.3 dB too high. Without the halving, the error is
  −0.9 to +2.3 dB.
- **The radar branch halves the on-tune energy by default**
  (`spectral_bound=true`, lines 141–143). The papers apply their
  spectral-bound correction ψ to average FDR, not to the impulse energy.
  For Br·τ ≥ 10, radar peak FDR is 1.3 to 2.5 dB too high with the
  default, and −1.0 to −0.5 dB with `spectral_bound=false`.

Average FDR is 0.2 to 2.3 dB below simulation off tune (up to 4.6 dB
where the true spectrum dips). This is the expected error of a spectral bound without the ψ correction, and it is
conservative.

The METHOD.md reference check shows the port matches the C# tool, so
these are differences between IFIRE and the papers, not port errors.

## Sources

| Short name | Document |
| --- | --- |
| TN-86-007 | P. Newhouse, *The Frequency-Dependent Rejection (FDR) Concept and its Application to EMC Analysis*, ECAC-TN-86-007, June 1986 |
| TR-81-100 | P. Newhouse, *A Simplified Method for Calculating the Bounds on the Emission Spectra of Chirp Radars (Revised)*, ESD-TR-81-100, August 1982 |
| TN-95-003 | G. Benoit and D. Wheeler, *An Analytical Model for Prediction of Peak FDR (PFDR)*, JSC-TN-95-003, December 1995 |
| RADCOM | RADCOM Engineering Theory, Section 4 (FDRCAL FDR and PFDR) |

## What matches the papers

| Item | Code | Source |
| --- | --- | --- |
| FDR is input power over power through the selectivity, in dB | `avg_irl_all`, line 567 | RADCOM Eq. 4-6, 4-7; TN-86-007 Eq. 4-14 |
| Δf is transmitter minus receiver frequency; selectivity read at f + Δf | lines 32–37, 549–555 | RADCOM p. 4-3 |
| On-tune and off-tune energy split at the midpoint between the 3 dB edges | lines 541–545, 612–620 | TN-95-003 Eq. 3-3, 3-4; RADCOM Eq. 4-17, 4-18 |
| Radar impulse energy E_on/2 over 1/Br, plus steady state E_off/τ | line 144 | TN-95-003 Eq. 3-5; RADCOM Eq. 4-19 |
| On-tune and off-tune terms added as amplitudes | lines 144, 182 | RADCOM Eq. 4-33, 4-39 (FDRCAL change) |
| Chirp energy ratio R_E for the three cases, with breakpoint 1/(πδ) | lines 168–176 | TN-95-003 Eq. 3-8; RADCOM Eq. 4-22 |
| Larger impulse gets E_on·R_E/(R_E + 1) | lines 176, 182 | TN-95-003 Eq. 3-10; RADCOM Eq. 4-24 |
| Chirp steady state from the selectivity at the nearer band edge | line 177 | TN-95-003 Table 4-4 (FDRFFT uses the start frequency) |
| On-tune chirp: PFDR = FDR + 10·log10(max(1/(Br·τ), Bout/Bc)) | lines 157–162 | TN-86-007 Table 4-3, Eq. 3-1 to 3-7 |
| Peak capped at FDR − η_i (output duty cycle ≤ 100%) | line 185 | RADCOM Eq. 4-12 |
| Peak FDR floored at 0 dB | line 187 | TN-95-003 p. 3-11 |
| Radar, Br·τ < 2: PFDR = FDR + OTR | line 136 | TN-86-007 Table 4-2 Eq. 2-1 gives FDR − 10·log10(Br·τ); the two agree when the emission 3 dB bandwidth is about 1/τ |
| Default chirp shift = emission 3 dB bandwidth | lines 150–152 | TR-81-100: the central lobe spans about Bc when Bc·τ ≫ 1 |

## Findings

### F1. Chirp: extra halving of on-tune energy (high)

`if br*pw > 1, on = on/2; end` (lines 179–181). The papers give the
larger impulse power as R_E·E_on/((R_E + 1)·(1/Br)) with no further
factor (TN-95-003 Eq. 3-13; RADCOM Eq. 4-27). The halving also ignores
the `spectral_bound` option, so a user can't turn it off.

Simulation (table below): code minus simulation is +1.6 to +5.3 dB.
With the halving removed and the rest of the code formula kept, it is
−0.9 to +2.3 dB.

### F2. Radar: `spectral_bound=true` by default (medium)

The papers correct a spectral bound with ψ (up to 3 dB) on the average
FDR (TN-86-007 Eq. 4-17 to 4-19; RADCOM Eq. 4-9). The peak model uses
the on-tune energy as is (TN-95-003 Eq. 3-5; its FDRFFT program
integrates the true spectrum). Halving E_on is a 3 dB ψ applied to the
impulse term only.

Simulation, Br·τ = 10 and 40, Δf ≥ Br: +1.3 to +2.5 dB with the default,
−1.0 to −0.5 dB without. At Br·τ = 4 (the TN-95-003 Table 4-3 case), the
default is closer (+0.4 to +1.1 dB against −2.6 to −1.6 dB).

### F3. Average FDR has no ψ correction (low, conservative)

With a spectral bound as input, average FDR is 0.2 to 2.3 dB below
simulation off tune for unmodulated pulses, and up to 4.6 dB below where
the true spectrum dips (Δf = 2.5 and 3 MHz in the Br·τ = 4 case). TN-86-007 Eq. 4-19 adds ψ;
TN-95-003 Table 4-3 adds ψ to the FDRCAL values. The code leaves it out.
Document this in METHOD.md, or add ψ as an option.

### F4. Off-tune switch at 0.5·Br, not 0.6·Br (low)

The code uses the off-tune model for |Δf| > Br/2, with IRL(±Br/2) as a
floor (lines 138, 145–146). TN-95-003 p. 3-7 and its FDRFFT program
switch at 0.6·Br. At Δf = 0.7·Br the code is 1.6 to 1.9 dB below
simulation (conservative).

### F5. Midpoint clamp differs when passbands overlap (low)

The code clamps the midpoint at the transmitter 3 dB edge (lines 543–545,
617–619). FDRFFT clamps it at the receiver 3 dB edge
(`max(bwif/2, ...)`, TN-95-003 Table 4-4). The two differ only when the
3 dB passbands overlap, which is near the off-tune switch.

### F6. Rise time fixed at τ/10 (low)

The R_E breakpoint uses δ = τ/10 (line 170). TN-95-003 Eq. 3-9 uses
δ = 2·δr·δf/(δr + δf) from the actual rise and fall times. Consider a
`rise_time_us` option. The lower bound |Δf|min > 1/(πτ) in Eq. 3-8 isn't
checked; it matters only when Br·τ < 2/π.

### F7. High chirp-rate steady-state adjustment not in the off-tune branch (low)

TN-95-003 p. 3-11 and RADCOM p. 4-23 scale the steady-state power by
Br·τss when the chirp rate is high. The off-tune branch (line 182) doesn't.
In the simulated cases this changed the result by 0.1 dB or less.

## Simulation check

`check_vs_pfdrsim.m` repeats the TN-95-003 PFDRSIM simulation (Table 4-1)
in base MATLAB: a trapezoidal pulse, unmodulated or linear FM, through
an np-pole analog Butterworth filter. The emission curve given to
`fdr_ifire_rev2` is the monotone upper envelope of the pulse's energy
spectrum. All parameters are generic values from the TN-95-003 test
grids. The first case repeats TN-95-003 Table 4-3; the simulation matches
the paper's PFDRSIM column within 0.3 dB.

Errors are code minus simulation, in dB. Positive means the code predicts
more rejection than the simulation (optimistic).

| Case | Δf (MHz) | FDR sim | FDR err | PFDR sim | PFDR err (default) | PFDR err (`spectral_bound=false`) |
| --- | --- | --- | --- | --- | --- | --- |
| Radar Br·τ=4 | 1 | 18.8 | −1.6 | 14.9 | +1.1 | −1.6 |
| Radar Br·τ=4 | 2 | 34.2 | −1.7 | 32.0 | +0.4 | −2.6 |
| Radar Br·τ=1 | 5 | 30.4 | −1.5 | 31.1 | −1.0 | −1.0 |
| Radar Br·τ=2 | 4 | 27.7 | −2.2 | 26.3 | −0.1 | −0.1 |
| Radar Br·τ=10 | 20 | 28.9 | −1.8 | 20.6 | +2.1 | −0.8 |
| Radar Br·τ=10 | 70 | 47.8 | −2.0 | 39.5 | +2.3 | −0.7 |
| Radar Br·τ=40 | 50 | 46.4 | −1.9 | 32.0 | +2.5 | −0.5 |
| Chirp Br·τ=2, Bc=3 | 10 | 35.6 | −0.6 | 33.1 | +3.1 | +3.1 |
| Chirp Br·τ=4, Bc=6 | 20 | 45.1 | −0.6 | 40.0 | +2.6 | +2.6 |
| Chirp Br·τ=40, Bc=40 | 50 | 50.5 | +0.8 | 33.2 | +5.2 | +5.2 |
| Chirp Br·τ=10, Bc=50 | 60 | 38.4 | +0.9 | 27.0 | +5.3 | +5.3 |

Run `check_vs_pfdrsim` for every case. Points in spectral nulls of the
true spectrum are left out: there, a bound overstates the power by
design (TN-86-007 Figure 4-4).

## Recommendations

1. Add `fdr_ifire_rev3` with the chirp halving tied to `spectral_bound`,
   and consider `spectral_bound=false` as the default. Keep rev2 as is,
   for reproducibility against the C# tool.
2. Add `check_vs_pfdrsim` cases to the test suite as tolerance checks
   (for example, peak error within ±3 dB off tune).
3. State in README.md that rev2 peak FDR can be optimistic by up to
   about 5 dB for chirp transmitters, and by 2 to 3 dB for unmodulated
   pulses with Br·τ ≥ 10.
