# Method

`fdr_ifire_rev3` ports the average and peak interference rejection loss
(IRL) of the IFIRE C# library (classes AvgIRL, IntegrationSectionData,
SpectrumCurve, and PeakIRL). Its peak rules follow the source papers where
IFIRE departs from them (see [rev3 changes](#rev3-changes)). IRL and FDR mean the same here: transmitter
power over the power that reaches the receiver, in dB.

## Curve model

- A curve is a list of (offset, attenuation) points, sorted by offset, with
  a 0 MHz point and points on both sides.
- Between two points with offsets of the same sign, attenuation is a
  straight line in dB against log10 of the offset. The slope is in dB per
  decade.
- A segment that touches or crosses 0 MHz, or joins two points of equal
  attenuation, has slope 0. Inside it, attenuation is the value of the
  point at its left end, except that a segment ending at the 0 MHz point
  from the left takes its left (outer) point's value. Curve set-up (below)
  gives monotone curves a flat 0 dB passband, so this rule has no effect
  for them.
- Past the outermost point on each side, the curve continues with its
  roll-off (default: the outer two points' slope, at most 120 dB per
  decade).
- Curve set-up (IFIRE SpectrumCurve.InitializeCurve): when the 0 MHz point
  isn't the first point and each side falls monotonically toward it, add
  the 0 dB points (DetermineDeltaFForZeroAttenuation: extrapolate the line
  through the two innermost sloped points on each side to 0 dB) and the
  3 dB points (DetermineDeltaFForNonZeroAttenuation with extrapolation).
  Otherwise, a curve with an exact 3 dB point gets the 3 dB points only.
  The 3 dB bandwidth is the distance between the 3 dB points.
- A 10 dB/decade segment or roll-off makes the closed-form power integrals
  0/0; the code uses their limit, the log of the band ratio.

## Average IRL

Δf is the transmitter tuned frequency minus the receiver tuned frequency:
the selectivity curve is read at f + Δf, where f is the offset from the
transmitter tuned frequency. For each separation Δf:

1. Add a point to the selectivity curve between the two passbands, at the
   midpoint `min((Brx/2 − Δf − Btx/2)/2, −Btx/2)` for Δf ≥ 0, or
   `max((−Brx/2 − Δf + Btx/2)/2, Btx/2)` for Δf < 0 (offsets in the
   transmitter frame; Brx and Btx are the 3 dB bandwidths).
2. Split the frequency axis at every emission point and every shifted
   selectivity point (selectivity offset − Δf), and add one decade-wide
   section past each end.
3. Integrate the product of the two linear curves over each section: closed
   form when both are flat, a power-law closed form when one is flat, and
   5-point Gauss-Legendre quadrature in dB otherwise.
4. Sum the sections in power. IRL = Pnorm − sum, where Pnorm is the emission
   curve's power integrated one decade past each of its ends.
5. The partial sum up to the midpoint is the on-tune energy for Δf > 0 (the
   off-tune energy for Δf ≤ 0); the rest is the other part.

On-tune rejection (OTR) is the average IRL at 0 MHz.

## Peak IRL

Br is the receiver 3 dB bandwidth (MHz) and τ the pulse width (µs).

**Unmodulated pulse (`waveform="radar"`).**

- If Br·τ < 2: peak = average + OTR.
- Otherwise, for |Δf| > Br/2:
  `peak = max(IRL(±Br/2), Pnorm − 10·log10((sqrt(E_on·Br·τ/2) + sqrt(E_off))²))`,
  with E_on halved when `spectral_bound` is true (default false), and the
  sign of ±Br/2 that of Δf. For |Δf| ≤ Br/2, peak = average.

**Linear FM chirp (`waveform="chirp"`).** With chirp shift Bc:

- The chirp band at Δf runs from Δf − Bc/2 to Δf + Bc/2 on the selectivity
  curve; r1 and r2 are the selectivities at its ends.
- For |Δf| ≤ (Br + Bc)/2: peak = average + 10·log10(max(1/(Br·τ), Bout/Bc)),
  where Bout is the output chirp bandwidth found from the selectivity curve
  3 dB above its lowest point in the band.
- Beyond that, the energy ratio R_E of the two edge impulses
  (JSC-TN-95-003 Eq. 3-8) gives q = R_E/(R_E + 1). Its breakpoint is
  1/(πδ), with δ = 2·δr·δf/(δr + δf) from the rise and fall times
  (default τ/10 each). Then
  `peak = max(IRL_edge, Pnorm − 10·log10((sqrt(E_on·Br·τ·q) + sqrt(Pnorm·rmax))²))`,
  where rmax is the larger of 10^(−r1/10) and 10^(−r2/10), E_on is halved
  when `spectral_bound` is true and Br·τ > 1, and IRL_edge is the adjusted
  IRL at ±(Br + Bc)/2.
- Peak is capped at average − 10·log10(τ·PRF/10⁶).

Peak IRL is floored at 0 dB for both waveforms.

## rev3 changes

`fdr_ifire_rev2` halves the on-tune energy in the chirp formula whenever
Br·τ > 1, and in the radar formula by default (`spectral_bound=true`). The
source papers don't: JSC-TN-95-003 Eq. 3-5 and 3-13 and RADCOM Eq. 4-19 and
4-27 use the on-tune energy as is. The papers' spectral-bound correction ψ
(ECAC-TN-86-007 Eq. 4-17 to 4-19) applies to average FDR. Against a
time-domain simulation, the halving makes peak FDR 1 to 5 dB too high.

`fdr_ifire_rev3` halves only when `spectral_bound` is true, defaults it to
false, and takes the pulse rise and fall times. `spectral_bound=true` with
the default rise and fall times reproduces rev2.

Average IRL is unchanged. It has no ψ correction, so with an emission
bound as input it is 0.2 to 2.3 dB below a simulation off tune
(conservative).

## Not ported

- Noise floors. The C# tool can floor a selectivity curve (for example
  at 80 dB); this port applies no floor to either curve, so attenuation
  keeps rising at the roll-off past the last point.
- Phase-coded, Barker-13, digital, PSK, MSK, and CPFSK waveforms.
- The effective duty cycle tables (they don't change IRL).

## Vectorization

For each separation, the section boundaries are the emission points, the
selectivity points minus Δf, and the midpoint. The function puts every
separation's boundaries in a column of one matrix, so all sections of all
separations are integrated in one pass. A boundary shared by two sources
makes a zero-width section with no power, so duplicates don't change the
sums. Adding the midpoint to the selectivity curve changes no attenuation
or slope when the points next to 0 MHz are flat; other curves take a
per-separation path that inserts the midpoint, as IFIRE does.

## Checks

- **Oracle.** The tests integrate the same curve model with `integral()`
  and match the average IRL to within 0.05 dB.
- **Closed forms.** Flat-top curves give the bandwidth ratio on tune; peak
  rules match their equations from the returned energies.
- **Reference output.** On a set of real-world curves, the port reproduced
  the peak FDR curves written by the C# tool to within the tool's 0.1 dB
  rounding, for both unmodulated pulse and chirp transmitters (rev1 and
  rev2 alike). Those curves aren't in this repository.
- **Time-domain simulation.** `reviews/paper-check/check_vs_pfdrsim.m`
  repeats the JSC-TN-95-003 PFDRSIM simulation in base MATLAB. Off tune,
  rev3 peak FDR is −2.6 to +2.3 dB from it, leaving out points in spectral
  dips and at 0.7·Br, where rev3 is lower (safe side). rev2 is up to
  +5.3 dB high (chirp) and +2.5 dB high (unmodulated, Br·τ ≥ 10).
  `tests/test_fdr_ifire_rev3.m` runs four of these cases.
- **Mutation check.** Of 13 deliberate single-line errors in rev2, the tests
  catch 11. One is equivalent in the vectorized path (the midpoint
  tolerance; the midpoint is an exact boundary there). The duty-cycle cap is
  not exercised: no test case was found where it binds.
