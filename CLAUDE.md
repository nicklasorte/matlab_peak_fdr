# CLAUDE.md — matlab_peak_fdr

MATLAB library for average and peak frequency dependent rejection (FDR) of
pulsed radar interference (a port of the IFIRE average and peak IRL
method). **Public repository: public and cleared material only.**

## When you use this library from another repo

1. Pin it as a submodule in `external/matlab_peak_fdr` at a commit. Don't
   copy the files and don't edit them in the other repo; fix bugs here and
   bump the pin.
2. Call `setup_peak_fdr_rev1()` once per session.
3. Call
   `fdr_ifire_rev3(tx_f_mhz, tx_att_db, rx_f_mhz, rx_att_db, delta_f_mhz, Name=Value)`.
   Pass every separation in one call; the function is vectorized over
   separations. `fdr_ifire_rev2` and `fdr_ifire_rev1` are superseded; don't
   use them for new work. To reproduce the C# tool, call rev3 with
   `spectral_bound=true`.
4. Read `README.md` for the inputs, options, and outputs, and
   `docs/METHOD.md` for the equations.

### Getting the inputs right

- Curves are **two-sided**: offsets from −X to +X MHz with a 0 MHz point
  (unlike FDR_itu_337, which takes one-sided descending offsets). To turn a
  one-sided curve into a two-sided one, mirror it:
  `f = [-off; flipud(off(1:end-1))]`, `a = [att; flipud(att(1:end-1))]`.
- Attenuations are positive dB below the peak, 0 dB in the passband.
- Monotone curves (falling toward 0 MHz on both sides) get their 0 dB and
  3 dB points added, as IFIRE does. Other curves need an explicit 3 dB
  point.
- `delta_f_mhz` is signed: **transmitter tuned frequency minus receiver
  tuned frequency** (the selectivity curve is read at f + Δf). Positive Δf
  puts the receiver below the transmitter. For an asymmetric curve, a
  directed link budget must use the sign that matches its geometry. For a
  required separation on both sides, take the smaller FDR of +Δf and −Δf.
- Choose `waveform`: `"radar"` for an unmodulated pulse, `"chirp"` for
  linear FM (give `chirp_shift_mhz`), `"none"` for average only. Pulse width
  is in µs and PRF in pulses per second. For chirp, give `rise_time_us` and
  `fall_time_us` when known (default τ/10).
- Leave `spectral_bound` false (the default) unless reproducing rev2.
- Use `peak_irl_db` with peak transmit power, `avg_irl_db` with average
  power.
- Pass `tx_rolloff_db_dec`/`rx_rolloff_db_dec` (above 0 dB per decade) when
  the source gives roll-offs; otherwise the outer two points set them (at
  most 120 dB per decade).
- Neither curve has a noise floor.
- Errors use the `fdr337:` prefix. Catch by identifier.

## Rules for changing this repo

- **No system information.** No real system names, parameters, curves,
  locations, frequencies, or results from any study, and no internal or
  pre-decisional material. Tests and examples use made-up curves.
- Don't mention private repositories by name, link, or path.
- No credentials or API keys.
- MATLAB R2025b, base MATLAB only. No toolbox dependencies.
- Version-suffixed files. Don't change the behavior of a `_revN` function
  that other repos use; add `_rev(N+1)` and mark the old one superseded in
  its help text.
- `arguments` blocks, `snake_case`, preallocation, `error()` with an
  `fdr337:` identifier. Fail loudly.
- Every function has unit tests in `tests/`. Write the test first and show
  it fails. Before each commit run `run_all_tests` and `checkcode` on every
  changed file, and fix or justify each message.
- Don't relax a test tolerance to make a test pass. Report the failure.
- Keep `README.md` and `docs/METHOD.md` in step with the code.
- Work on a branch, then merge to `main`.

## Layout

| Path | Contents |
| --- | --- |
| `src/fdr_ifire_rev3.m` | Average and peak FDR (current, vectorized) |
| `src/fdr_ifire_rev2.m` | Superseded; IFIRE peak rules, kept for reproducibility |
| `src/fdr_ifire_rev1.m` | Superseded; kept for reproducibility |
| `tests/test_fdr_ifire_rev3.m` | rev3 peak changes, rev2 regression, time-domain simulation checks |
| `tests/test_fdr_ifire_rev2.m` | Oracle, closed-form, peak-rule, red team, and rev1-regression tests |
| `tests/test_fdr_ifire_rev1.m` | rev1's tests |
| `examples/example_peak_fdr_rev1.m` | Runnable example with synthetic curves |
| `docs/METHOD.md` | Curve model, integration, peak rules, vectorization, checks |
| `reviews/red-team/` | Red team reviews |
| `reviews/paper-check/` | Check against the source papers and a time-domain simulation |
| `setup_peak_fdr_rev1.m` | Adds `src/` to the path |
| `run_all_tests.m` | Runs the suite and errors on any failure |
| `.github/workflows/matlab-tests.yml` | CI: runs `run_all_tests` on R2025b |
