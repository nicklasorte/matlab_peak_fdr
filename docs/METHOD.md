# Method

`fdr_ifire_rev1` ports the average and peak interference rejection loss
(IRL) of the IFIRE C# library (classes AvgIRL, IntegrationSectionData,
SpectrumCurve, and PeakIRL). IRL and FDR mean the same here: transmitter
power over the power that reaches the receiver, in dB.

## Curve model

- A curve is a list of (offset, attenuation) points, sorted by offset, with
  a 0 MHz point and points on both sides.
- Between two points with offsets of the same sign, attenuation is a
  straight line in dB against log10 of the offset. The slope is in dB per
  decade.
- A segment that touches or crosses 0 MHz, or joins two points of equal
  attenuation, is flat at the attenuation of its outer point. Give curves a
  flat passband (0 dB points on both sides of 0 MHz) so this rule has no
  effect.
- Past the outermost point on each side, the curve continues with its
  roll-off (default: the outer two points' slope, at most 120 dB per
  decade).
- The 3 dB bandwidth comes from the 3 dB points (or interpolation and the
  roll-offs).

## Average IRL

For each separation Δf:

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
  with E_on halved when `spectral_bound` is on, and the sign of ±Br/2 that
  of Δf. For |Δf| ≤ Br/2, peak = average.

**Linear FM chirp (`waveform="chirp"`).** With chirp shift Bc:

- The chirp band at Δf runs from Δf − Bc/2 to Δf + Bc/2 on the selectivity
  curve; r1 and r2 are the selectivities at its ends.
- For |Δf| ≤ (Br + Bc)/2: peak = average + 10·log10(max(1/(Br·τ), Bout/Bc)),
  where Bout is the output chirp bandwidth found from the selectivity curve
  3 dB above its lowest point in the band.
- Beyond that, with a rise time of τ/10, the ratio of the unmodulated-pulse
  spectrum at the two band edges gives q = ratio/(ratio + 1), and
  `peak = max(IRL_edge, Pnorm − 10·log10((sqrt(E_on·Br·τ·q) + sqrt(Pnorm·rmax))²))`,
  where rmax is the larger of 10^(−r1/10) and 10^(−r2/10), E_on is halved
  when Br·τ > 1, and IRL_edge is the adjusted IRL at ±(Br + Bc)/2.
- Peak is capped at average − 10·log10(τ·PRF/10⁶).

Peak IRL is floored at 0 dB for both waveforms.

## Not ported

- Noise floors. The C# tool can floor a selectivity curve (for example
  at 80 dB); this port applies no floor to either curve, so attenuation
  keeps rising at the roll-off past the last point.
- Phase-coded, Barker-13, digital, PSK, MSK, and CPFSK waveforms.
- The effective duty cycle tables (they don't change IRL).
- IFIRE's own 3 dB bandwidth interpolation for curves without explicit
  3 dB points (this port uses the points and the roll-offs).

## Checks

- **Oracle.** The tests integrate the same curve model with `integral()`
  and match the average IRL to within 0.05 dB.
- **Closed forms.** Flat-top curves give the bandwidth ratio on tune; peak
  rules match their equations from the returned energies.
- **Reference output.** On a set of real-world curves, the port reproduced
  the peak FDR curves written by the C# tool to within the tool's 0.1 dB
  rounding, for both unmodulated pulse and chirp transmitters. Those curves
  aren't in this repository.
