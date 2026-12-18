function out = fdr_ifire_rev3(tx_f_mhz, tx_att_db, rx_f_mhz, rx_att_db, delta_f_mhz, opts)
%FDR_IFIRE_REV3 Average and peak interference rejection loss (IRL), IFIRE method.
%
%   out = fdr_ifire_rev3(tx_f_mhz, tx_att_db, rx_f_mhz, rx_att_db,
%       delta_f_mhz, Name=Value)
%
%   rev3 is fdr_ifire_rev2 with three peak FDR changes, from a check
%   against the source papers and a time-domain simulation
%   (reviews/paper-check/2026-12-18-paper-check.md). Average IRL is
%   unchanged.
%   1. The chirp branch halves the on-tune energy only when
%      spectral_bound is true. rev2 halved it whenever Br*tau > 1, which
%      made chirp peak FDR 2 to 5 dB too high.
%   2. spectral_bound defaults to false. The papers (JSC-TN-95-003
%      Eq. 3-5 and 3-13, RADCOM Eq. 4-19 and 4-27) use the on-tune energy
%      as is. Set spectral_bound=true to reproduce rev2 and the C# tool.
%   3. rise_time_us and fall_time_us set the chirp energy-ratio
%      breakpoint 1/(pi*delta), delta = 2*rise*fall/(rise + fall)
%      (JSC-TN-95-003 Eq. 3-9). Default tau/10 each, as in rev2.
%
%   A MATLAB port of the average and peak IRL (FDR) calculation in the
%   IFIRE C# library (classes AvgIRL, IntegrationSectionData, SpectrumCurve
%   and PeakIRL). It is a second FDR method beside fdr_sm337_vec_rev1, for
%   comparison. The two differ in the curve model:
%
%   - IFIRE draws each curve segment as a straight line in dB against
%     log10 of the frequency offset (dB per decade). A segment that touches
%     the 0 MHz point is flat. fdr_sm337_vec_rev1 interpolates in dB
%     against linear frequency.
%   - IFIRE extends each curve one decade past its end points with the
%     roll-offs, and integrates both curves section by section (closed form
%     where one curve is flat, 5-point Gauss-Legendre in dB otherwise).
%   - IFIRE adds a peak IRL for pulsed transmitters (unmodulated pulse and
%     linear FM chirp), from the on-tune and off-tune energy split at the
%     selectivity curve midpoint (ECAC-TN-95-003 model, as IFIRE codes it).
%
%   Average IRL is FDR in the SM.337 sense: transmitter power over the
%   power through the receiver, in dB. Peak IRL is the same for peak
%   power; IFIRE floors it at 0 dB.
%
%   INPUTS
%   tx_f_mhz, tx_att_db  Two-sided emission curve: offsets (MHz) in any
%                        order, with a 0 MHz point, and positive
%                        attenuation (dB) at each.
%   rx_f_mhz, rx_att_db  Two-sided selectivity curve, same rules.
%   delta_f_mhz          Separations (MHz), signed: transmitter tuned
%                        frequency minus receiver tuned frequency. Curve
%                        offsets are frequency minus tuned frequency, and
%                        the selectivity curve is read at f + delta_f,
%                        as in IFIRE. Positive delta_f: receiver tuned
%                        below the transmitter.
%
%   NAME-VALUE OPTIONS
%   waveform         "none" (default: average only, peak = average),
%                    "radar" (unmodulated pulse), or "chirp" (linear FM).
%   pulse_width_us   Pulse width (us). Needed for radar and chirp.
%   prf_pps          Pulse repetition frequency (pulses per second).
%   chirp_shift_mhz  Chirp frequency shift (MHz); 0 or less uses the
%                    emission 3 dB bandwidth, as IFIRE does.
%   spectral_bound   false (default): use the on-tune energy as is.
%                    true: halve it in the radar and chirp peak formulas
%                    (chirp only when Br*tau > 1), as IFIRE's IRCAS
%                    driver does; this reproduces rev2.
%   rise_time_us, fall_time_us
%                    Pulse rise and fall times (us), for the chirp
%                    energy ratio. Default: pulse_width_us/10 each.
%   tx_rolloff_db_dec, rx_rolloff_db_dec
%                    [left right] roll-offs (dB/decade, positive). Default:
%                    the slope of the two outermost points on each side,
%                    at most 120 dB/decade (IFIRE CalcRolloffs).
%
%   OUTPUT (struct)
%   delta_f_mhz      The separations, as given (column).
%   avg_irl_db       Average IRL (dB).
%   peak_irl_db      Peak IRL (dB); equals avg_irl_db for waveform "none".
%   otr_db           Average IRL at 0 MHz (on-tune rejection).
%   on_energy, off_energy  Linear on-tune and off-tune energy split.
%   tx_bw3_mhz, rx_bw3_mhz, tx_norm_power_db, duty_cycle_in_db,
%   tx_rolloff_db_dec, rx_rolloff_db_dec
%
%   Curve set-up follows IFIRE (SpectrumCurve.InitializeCurve): when each
%   side of a curve falls monotonically toward 0 MHz, the 0 dB points are
%   added by extrapolating the two innermost sloped points on each side,
%   and the 3 dB points are added (interpolated in dB per decade, or
%   extrapolated with the roll-offs). Curves that aren't monotone need an
%   explicit 3 dB point. A curve with no 3 dB bandwidth is an error.
%
%   No noise floor: neither curve is floored (the C# tool can floor a
%   selectivity curve at 80 dB); past its last point each curve keeps
%   falling at its roll-off. A 10 dB/decade segment or roll-off, where the
%   closed forms divide 0 by 0, uses the logarithmic limit.
%
%   Not ported: the phase-coded, Barker, digital, PSK, MSK and CPFSK
%   waveforms, and the effective duty cycle tables, which don't change IRL.
%
%   Speed: the sections of each separation are integrated in one
%   vectorized pass (no per-section function calls), and curve lookups
%   are vectorized.
%
%   Example
%     o = fdr_ifire_rev3([-10 -1 -0.5 -0.4 0 0.4 0.5 1 10], [60 20 3 0 0 0 3 20 60], ...
%         [-5 -0.5 -0.25 -0.2 0 0.2 0.25 0.5 5], [60 20 3 0 0 0 3 20 60], 0:1:20, ...
%         waveform="radar", pulse_width_us=1, prf_pps=1000);
%
%   See also setup_peak_fdr_rev1, fdr_ifire_rev2, fdr_sm337_vec_rev1 (FDR_itu_337).

arguments
    tx_f_mhz (:,1) double {mustBeFinite}
    tx_att_db (:,1) double {mustBeFinite}
    rx_f_mhz (:,1) double {mustBeFinite}
    rx_att_db (:,1) double {mustBeFinite}
    delta_f_mhz (:,1) double {mustBeFinite}
    opts.waveform (1,1) string {mustBeMember(opts.waveform, ["none", "radar", "chirp"])} = "none"
    opts.pulse_width_us (1,1) double = NaN
    opts.prf_pps (1,1) double = NaN
    opts.chirp_shift_mhz (1,1) double = 0
    opts.spectral_bound (1,1) logical = false
    opts.rise_time_us (1,1) double = NaN
    opts.fall_time_us (1,1) double = NaN
    opts.tx_rolloff_db_dec (1,:) double = []
    opts.rx_rolloff_db_dec (1,:) double = []
end

tx = make_curve(tx_f_mhz, tx_att_db, opts.tx_rolloff_db_dec, true, "tx");
rx = make_curve(rx_f_mhz, rx_att_db, opts.rx_rolloff_db_dec, false, "rx");
if opts.waveform ~= "none"
    if ~(isfinite(opts.pulse_width_us) && opts.pulse_width_us > 0 && isfinite(opts.prf_pps) && opts.prf_pps > 0)
        error("fdr337:ifireWaveform", "Waveform %s needs pulse_width_us and prf_pps above 0.", opts.waveform);
    end
    if ~isfinite(opts.chirp_shift_mhz)
        error("fdr337:ifireWaveform", "chirp_shift_mhz must be finite (0 or less uses the emission 3 dB bandwidth).");
    end
    for edge = ["rise_time_us", "fall_time_us"]
        v = opts.(edge);
        if ~isnan(v) && ~(isfinite(v) && v > 0)
            error("fdr337:ifireWaveform", "%s must be above 0 and finite (leave it unset for pulse_width_us/10).", edge);
        end
        if isnan(v)
            opts.(edge) = opts.pulse_width_us/10;
        end
    end
end

[avg, on_e, off_e] = avg_irl_all(tx, rx, delta_f_mhz);
otr = avg_irl_all(tx, rx, 0);

out = struct(delta_f_mhz=delta_f_mhz, avg_irl_db=avg, peak_irl_db=avg, otr_db=otr, ...
    on_energy=on_e, off_energy=off_e, tx_bw3_mhz=tx.bw3, rx_bw3_mhz=rx.bw3, ...
    tx_norm_power_db=tx.pnorm, duty_cycle_in_db=0, ...
    tx_rolloff_db_dec=[tx.left_roll tx.right_roll], rx_rolloff_db_dec=[rx.left_roll rx.right_roll]);
if opts.waveform == "none"
    return
end
pw = opts.pulse_width_us;
duty_db = 10*log10(pw*opts.prf_pps/1e6);
out.duty_cycle_in_db = duty_db;
br = rx.bw3;
pnorm_w = 10^(tx.pnorm/10);
peak = avg;
df = delta_f_mhz;
neg = df < 0;

if opts.waveform == "radar"
    bw2 = avg_irl_all(tx, rx, [br/2; -br/2])';
    if br*pw < 2
        peak = avg + otr;
    else
        k = abs(df) > 0.5*br;
        on = max(on_e(k), 1e-36);
        off = max(off_e(k), 1e-36);
        if opts.spectral_bound
            on = on/2;
        end
        p_out = (sqrt(on*br*pw/2) + sqrt(off)).^2;
        edge = bw2(1 + neg(k))';
        peak(k) = max(edge, 10*log10(pnorm_w./p_out));
    end
else    % chirp
    cs = opts.chirp_shift_mhz;
    if cs <= 0
        cs = tx.bw3;
    end
    del_f = (br + cs)/2;
    [t1, t2, i1, i2, r1, r2] = r1r2(del_f, cs, rx);
    adj = 10*log10(max(1/(br*pw), chirp_bandwidth(rx, pw, cs, t1, t2, i1, i2, r1, r2)/cs));
    bw2 = avg_irl_all(tx, rx, [del_f; -del_f])' + adj;
    small = abs(df) <= (br + cs)/2;
    for k = find(small)'    % on-tune chirp band: few separations, a curve search each
        [t1, t2, i1, i2, r1, r2] = r1r2(df(k), cs, rx);
        cbw = chirp_bandwidth(rx, pw, cs, t1, t2, i1, i2, r1, r2);
        peak(k) = avg(k) + 10*log10(max(1/(br*pw), cbw/cs));
    end
    k = ~small;    % off-tune: vectorized over separations
    t1 = df(k) - cs/2;
    t2 = df(k) + cs/2;
    r1 = att_at(rx, t1);
    r2 = att_at(rx, t2);
    df_max = max(abs(t1), abs(t2));
    df_min = min(abs(t1), abs(t2));
    delta = 2*opts.rise_time_us*opts.fall_time_us/(opts.rise_time_us + opts.fall_time_us);
    bp = 1/(pi*delta);    % JSC-TN-95-003 Eq. 3-8, 3-9
    ratio = (df_max./df_min).^4;
    b1 = df_min <= bp & df_max <= bp;
    b2 = df_min <= bp & df_max > bp;
    ratio(b1) = (df_max(b1)./df_min(b1)).^2;
    ratio(b2) = df_max(b2).^4./(bp^2*df_min(b2).^2);
    q = ratio./(ratio + 1);
    r_max = max(10.^(-r1/10), 10.^(-r2/10));
    on = max(on_e(k), 1e-36);
    if opts.spectral_bound && br*pw > 1    % rev2 halved here regardless
        on = on/2;
    end
    p_out = (sqrt(on*br*pw.*q) + sqrt(pnorm_w*r_max)).^2;
    edge = bw2(1 + neg(k))';
    peak(k) = max(edge, 10*log10(pnorm_w./p_out));
    peak = min(peak, avg - duty_db);    % CheckPeak4RadarWFs
end
out.peak_irl_db = max(peak, 0);
end

% =========================================================================
function c = make_curve(f, a, roll, is_tx, name)
% SpectrumCurve constructor and InitializeCurve.
if numel(f) ~= numel(a) || numel(f) < 3
    error("fdr337:ifireCurve", "The %s curve needs matching offsets and attenuations, 3 points or more.", name);
end
[f, k] = sort(f);
a = a(k);
if any(diff(f) == 0)
    error("fdr337:ifireCurve", "The %s curve repeats an offset.", name);
end
if ~any(f == 0) || f(1) >= 0 || f(end) <= 0
    error("fdr337:ifireCurve", "The %s curve needs a 0 MHz point and points on both sides.", name);
end
if any(a < 0)
    error("fdr337:ifireCurve", "The %s curve has a negative attenuation.", name);
end
if isempty(roll)    % CalcRolloffs: outer two points, at most 120 dB/decade
    roll = [min(120, abs((a(1) - a(2))/log10(f(1)/f(2)))), ...
        min(120, abs((a(end) - a(end-1))/log10(f(end)/f(end-1))))];
end
if numel(roll) ~= 2 || any(~isfinite(roll)) || any(roll <= 0)
    error("fdr337:ifireCurve", "The %s roll-off must be [left right], above 0 dB/decade.", name);
end
c = struct(f=f, a=a, left_roll=roll(1), right_roll=roll(2));
z = find(f == 0);
if monotone_to_zero(a, z)    % Test2AddPoints
    c = add_points(c, zero_att_offsets(c));    % AddPoints2Curve(points, 0)
    [c, c.bw3] = add_3db(c);                   % CalcBW3dB adds its points
elseif any(abs(a - 3) < 1e-12)
    [c, c.bw3] = add_3db(c);
else
    c.bw3 = NaN;
end
if ~(isfinite(c.bw3) && c.bw3 > 0)
    error("fdr337:ifireCurve", "The %s curve has no 3 dB bandwidth.", name);
end
c.slopes = sector_slopes(c);
c.pnorm = NaN;
if is_tx
    c.pnorm = norm_power(c);
end
end

function tf = monotone_to_zero(a, z)
% Test2AddPoints: a 0 MHz point that isn't first, the left side
% nonincreasing toward it, the right side nondecreasing away from it.
tf = z > 1 && all(diff(a(1:z)) <= 0) && all(diff(a(z:end)) >= 0);
end

function c = add_points(c, x)
% Add the points x at the curve's attenuation 0 or 3 dB, skipping
% offsets already on the curve and values that aren't finite.
for j = 1:size(x, 2)
    v = x(:, j);
    if isfinite(v(1)) && ~any(c.f == v(1))
        c.f(end+1, 1) = v(1);
        c.a(end+1, 1) = v(2);
    end
end
[c.f, k] = sort(c.f);
c.a = c.a(k);
end

function [c, bw] = add_3db(c)
% CalcBW3dB -> DetermineBandwidth4GivenAttenuation(curve, 3, true, ...).
d = nonzero_att_offsets(c, 3);
if any(isnan(d))
    bw = NaN;
    return
end
c = add_points(c, [d; 3 3]);
bw = d(2) - d(1);
end

function d = zero_att_offsets(c)
% DetermineDeltaFForZeroAttenuation (C# SpectrumCurveCalculations), as a
% 2-by-2 [offsets; attenuations] for add_points.
f = c.f; a = c.a;
d = [NaN NaN; 0 0];
z0 = find(abs(a) < 1e-12);
if ~isempty(z0)
    d(1, 1) = f(z0(1));
    d(1, 2) = f(z0(end));
end
nb = nnz(a > 0 & f < 0);               % points below 0 MHz with attenuation
fp = find(a > 0 & f > 0, 1);           % first such point above 0 MHz
na = nnz(a > 0 & f > 0);
if isnan(d(1, 1)) || d(1, 1) >= 0
    if nb > 1
        s = det_slope(f(nb-1), a(nb-1), f(nb), a(nb));
        d(1, 1) = f(nb)*10^(-a(nb)/s);
    end    % one sloped point: C# extrapolates with the roll-off, which
           % AddPoints2Curve(points, 0) passes as NaN, so no point
end
if isnan(d(1, 2)) || d(1, 2) <= 0
    if na > 1
        s = det_slope(f(fp), a(fp), f(fp+1), a(fp+1));
        d(1, 2) = f(fp)*10^(-a(fp)/s);
    end
end
end

function d = nonzero_att_offsets(c, att)
% DetermineDeltaFForNonZeroAttenuation with extrapolation allowed, ported
% with C# 0-based indices i -> MATLAB i+1.
F = c.f; A = c.a; n = numel(F);
eq = @(x, y) abs(x - y) <= 1e-12*max(1, abs(y));
ds = @(i, j) det_slope(F(i+1), A(i+1), F(j+1), A(j+1));
d = [NaN NaN];
last_neg = find(F >= 0, 1) - 2;        % 0-based index of the last negative point
if F(last_neg + 2) > 0
    first_pos = last_neg + 1;
elseif last_neg + 2 < n
    first_pos = last_neg + 2;
else
    first_pos = -1;
end
% Negative side.
if att > A(1)
    d(1) = F(1);
    if F(2) < 0, s = ds(1, 0); else, s = c.left_roll; end
    if ~isnan(s), d(1) = d(1)*10^((att - A(1))/s); end
elseif eq(att, A(1))
    d(1) = F(1);
else
    below = -1;
    for i = 0:n-1
        if eq(att, A(i+1)), d(1) = F(i+1); break, end
        if A(i+1) < att, below = i; break, end
    end
    if isnan(d(1))
        if below == -1
            if last_neg > 0
                s = ds(last_neg - 1, last_neg);
                d(1) = F(last_neg + 1)*10^((att - A(last_neg + 1))/s);
            elseif last_neg == 0
                d(1) = F(1)*10^((att - A(1))/c.left_roll);
            end
        elseif below > 0 && below <= last_neg
            s = ds(below - 1, below);
            d(1) = F(below + 1)*10^((att - A(below + 1))/s);
        elseif below > 1
            s = ds(below - 2, below - 1);
            d(1) = F(below)*10^((att - A(below))/s);
        elseif below == 1
            d(1) = F(1)*10^((att - A(1))/c.left_roll);
        end
    end
end
% Positive side.
if att > A(n)
    d(2) = F(n);
    if F(n-1) > 0, s = ds(n-2, n-1); else, s = c.right_roll; end
    if ~isnan(s), d(2) = d(2)*10^((att - A(n))/s); end
elseif eq(att, A(n))
    d(2) = F(n);
else
    below = -1;
    for i = n-1:-1:1
        if eq(att, A(i+1)), d(2) = F(i+1); break, end
        if A(i+1) < att, below = i; break, end
    end
    if isnan(d(2))
        if below == -1
            if first_pos >= 0 && first_pos < n-1
                s = ds(first_pos, first_pos + 1);
                d(2) = F(first_pos + 1)*10^((att - A(first_pos + 1))/s);
            elseif first_pos == n-1
                d(2) = F(n)*10^((att - A(n))/c.right_roll);
            end
        elseif below >= first_pos && below < n-1
            s = ds(below, below + 1);
            d(2) = F(below + 1)*10^((att - A(below + 1))/s);
        elseif below < n-2
            s = ds(below + 1, below + 2);
            d(2) = F(below + 2)*10^((att - A(below + 2))/s);
        elseif below < n-1
            d(2) = F(below + 2)*10^((att - A(below + 2))/c.right_roll);
        end
    end
end
if d(1) > 0, d(1) = NaN; end
if d(2) < 0, d(2) = NaN; end
end

function s = det_slope(f1, a1, f2, a2)
% DetermineSlope: dB per decade; 0 for a flat pair or one across 0 MHz.
s = 0;
r = f2/f1;
if a2 ~= a1 && r > 0 && isfinite(r)
    s = (a2 - a1)/log10(r);
end
end

function s = sector_slopes(c)
% DetermineSectorSlopes (vectorized): dB per decade between points; 0
% where the level doesn't change or the segment touches or crosses 0 MHz.
num = diff(c.a);
r = c.f(2:end)./c.f(1:end-1);
inner = zeros(numel(num), 1);
k = num ~= 0 & r > 0 & isfinite(r);
inner(k) = num(k)./log10(r(k));
s = [c.left_roll; inner; c.right_roll];
end

function p = norm_power(c)
% DetermineXmtrNormalizedPower: linear power under the emission curve,
% one decade past each end.
f = c.f; a = c.a; s = c.slopes;
p = decade(s(1), a(1), -f(1));
for i = 1:numel(f)-1
    if s(i+1) == 0
        p = p + 10^(-0.1*a(i))*(f(i+1) - f(i));
    else
        p = p + integrate_region(s(i+1), a(i), f(i), f(i+1));
    end
end
p = 10*log10(p + decade(s(end), a(end), f(end)));
end

function p = decade(slope, a0, f0)
% Power of a power-law skirt from |f0| to 10*|f0| (f0 > 0 here).
e = 0.1*slope;
alpha = 10^(-0.1*a0);
if abs(1 - e) < 1e-9    % 10 dB/decade: the 1/x limit
    p = alpha*f0*log(10);
else
    p = f0^e*alpha/(1 - e)*((10*f0)^(1 - e) - f0^(1 - e));
end
end

function r = integrate_region(slope, init, lb, rb)
% SpectrumCurve.IntegrateRegion, with the logarithmic limit at
% 10 dB/decade.
ex = 1 - slope/10;
if abs(ex) < 1e-9
    r = 10^(-init/10)*abs(lb)^(slope/10)*abs(log(abs(rb)/abs(lb)));
    return
end
t1 = abs(lb)^ex;
t2 = abs(rb)^ex;
r = 0;
if isfinite(t1) && isfinite(t2)
    v = -init + slope*log10(abs(lb)) + 10*log10(abs((t2 - t1)/ex));
    r = 10^(v/10);
end
end

function att = att_at(c, x)
% DetermineAttenuationForOffsetFreq, vectorized over x.
f = c.f; a = c.a; s = c.slopes; n = numel(f);
att = NaN(size(x));
i = 1 + sum(f(:)' < x(:), 2);    % first point at or above x
i = reshape(i, size(x));
lo = x < f(1);
hi = x > f(n);
att(lo) = a(1) + log10(x(lo)/f(1))*s(1);
att(hi) = a(n) + log10(x(hi)/f(n))*s(end);
att(x == f(1)) = a(1);
att(x == f(n)) = a(n);
m = ~lo & ~hi & ~(x == f(1)) & ~(x == f(n));
im = i(m); xm = x(m);
v = NaN(size(xm));
at_pt = xm == f(im);
flat = ~at_pt & a(im) == a(im - 1);
from0 = ~at_pt & ~flat & f(im - 1) == 0;
x0 = ~at_pt & ~flat & ~from0 & xm == 0;
rest = ~at_pt & ~flat & ~from0 & ~x0;
v(at_pt) = a(im(at_pt));
v(flat) = a(im(flat));
v(from0) = a(im(from0) - 1);
v(x0) = (a(im(x0) - 1) + a(im(x0)))/2;
idx = find(rest);
ii = im(idx);
ratio = xm(idx)./f(ii - 1);
vr = a(ii - 1);
pos = ratio > 0;
vr(pos) = vr(pos) + log10(ratio(pos)).*s(ii(pos));
v(idx) = vr;
att(m) = v;
end

function s = slope_at(c, x)
% DetermineSlopeForOffsetFreq, vectorized over x.
i = 1 + sum(c.f(:)' < x(:), 2);
s = c.slopes(max(2, i));
s(x(:) < c.f(1)) = c.slopes(1);
s(x(:) > c.f(end)) = c.slopes(end);
s = reshape(s, size(x));
end

function [fn, fp] = offsets_for_att(c, att)
% DetermineOffsetFreqsForAttenuation.
f = c.f; a = c.a; n = numel(f);
fn = NaN; fp = NaN;
if att > a(1)
    fn = f(1)*10^(abs(a(1) - att)/c.left_roll);
elseif att == a(1)
    fn = f(1);
else
    for i = 2:n
        if f(i) >= 0, break, end
        if att == a(i)
            fn = f(i); break
        elseif att >= a(i)
            sl = (a(i) - a(i-1))/log10(f(i)/f(i-1));
            fn = f(i-1)*10^((att - a(i-1))/sl); break
        end
    end
end
if att > a(n)
    fp = f(n)*10^(abs(a(n) - att)/c.right_roll);
elseif att == a(n)
    fp = f(n);
else
    for i = n-1:-1:2
        if f(i) <= 0, break, end
        if att == a(i)
            fp = f(i); break
        elseif att >= a(i)
            sl = (a(i+1) - a(i))/log10(f(i+1)/f(i));
            fp = f(i)*10^(abs(a(i) - att)/sl); break
        end
    end
end
end

function [irl, on_e, off_e] = avg_irl_all(tx, rx, df)
% Average IRL and on/off-tune energy for every separation in one pass.
% Each separation's sections come from the emission points, the shifted
% selectivity points, and the midpoint, as columns of one matrix. A
% boundary that two sources share makes a zero-width section with no
% power, so duplicates don't change the sums. Adding the midpoint to the
% selectivity curve changes no attenuation or slope when the points next
% to 0 MHz have the 0 MHz point's attenuation (a flat passband); other
% curves take the per-separation path (avg_irl), which inserts it.
df = df(:);
nd = numel(df);
if nd == 0
    irl = zeros(0, 1); on_e = zeros(0, 1); off_e = zeros(0, 1);
    return
end
z = find(rx.f == 0);
if ~(rx.a(z - 1) == rx.a(z) && rx.a(z + 1) == rx.a(z))
    irl = NaN(nd, 1); on_e = NaN(nd, 1); off_e = NaN(nd, 1);
    for k = 1:nd
        [irl(k), on_e(k), off_e(k)] = avg_irl(tx, rx, df(k));
    end
    return
end
h = rx.bw3/2;
t = tx.bw3/2;
mid = max((-h - df + t)/2, t);
p = df >= 0;
mid(p) = min((h - df(p) - t)/2, -t);
b = sort([repmat(tx.f, 1, nd); rx.f - df'; mid'], 1);
lb = [10*b(1, :); b];
rb = [b; 10*b(end, :)];
d = repmat(df', size(lb, 1), 1);
m = (lb + rb)/2;
rs = slope_at(rx, m + d);
ts = slope_at(tx, m);
rs([1 end], :) = repmat([rx.left_roll; rx.right_roll], 1, nd);
ts([1 end], :) = repmat([tx.left_roll; tx.right_roll], 1, nd);
ri = att_at(rx, lb + d);
ti = att_at(tx, lb);
r = reshape(integrate_sections(lb(:), rb(:), rs(:), ri(:), ts(:), ti(:), d(:)), size(lb));
top = max(r, [], 1);
cum = cumsum(10.^((r - top)/10), 1);    % power sums, scaled to avoid underflow
total = top + 10*log10(cum(end, :));
hit = abs(rb - mid') < 1e-4;
[ns, ~] = size(rb);
j = max(hit.*(1:ns)', [], 1);           % last hit in each column; 0 = none
low = NaN(1, nd);
k = j > 0;
low(k) = top(k) + 10*log10(cum(sub2ind(size(cum), j(k), find(k))));
irl = (tx.pnorm - total)';
low = low';
total = total';
on_e = NaN(nd, 1);
off_e = NaN(nd, 1);
pos = df > 0;
on_e(pos) = 10.^(low(pos)/10);
off_e(pos) = max(0, 10.^(total(pos)/10) - on_e(pos));
off_e(~pos) = 10.^(low(~pos)/10);
on_e(~pos) = max(0, 10.^(total(~pos)/10) - off_e(~pos));
end

function [irl, on_e, off_e] = avg_irl(tx, rx, df)
% AvgIRL.CalculateAvgIRL for one separation: every section at once.
[rxm, mid] = add_midpoint(rx, tx.bw3, df);
b = unique([tx.f; rxm.f - df]);    % sorted, distinct
lb = [10*b(1); b];
rb = [b; 10*b(end)];
m = (lb + rb)/2;
rs = slope_at(rxm, m + df);
ts = slope_at(tx, m);
rs([1 end]) = [rxm.left_roll; rxm.right_roll];
ts([1 end]) = [tx.left_roll; tx.right_roll];
ri = att_at(rxm, lb + df);
ti = att_at(tx, lb);
r = integrate_sections(lb, rb, rs, ri, ts, ti, df);
top = max(r);
lin = 10.^((r - top)/10);    % power sum in linear units, scaled to avoid underflow
cum = cumsum(lin);
total = top + 10*log10(cum(end));
j = find(abs(rb - mid) < 1e-4, 1, "last");
low = NaN;
if ~isempty(j)
    low = top + 10*log10(cum(j));
end
irl = tx.pnorm - total;
if df > 0
    on_e = 10^(low/10);
    off_e = max(0, 10^(total/10) - on_e);
else
    off_e = 10^(low/10);
    on_e = max(0, 10^(total/10) - off_e);
end
end

function [c, mid] = add_midpoint(rx, tx_bw, df)
% AddMidPoint2SelectivityCurve.
h = rx.bw3/2;
t = tx_bw/2;
if df >= 0
    mid = min((h - df - t)/2, -t);
else
    mid = max((-h - df + t)/2, t);
end
c = rx;
x = mid + df;
if ~any(c.f == x)
    c.f = [c.f; x];
    c.a = [c.a; att_at(rx, x)];
    [c.f, k] = sort(c.f);
    c.a = c.a(k);
    c.slopes = sector_slopes(c);
end
end

function r = integrate_sections(lb, rb, rs, ri, ts, ti, df)
% IntegrationSectionData.IntegrateSection for all sections at once: dB of
% the linear integral of emission times selectivity over [lb, rb].
r = NaN(size(lb));
both = ts == 0 & rs == 0;
r(both) = 10*log10(rb(both) - lb(both)) - ti(both) - ri(both);
k = rs == 0 & ~both;    % emission sloped, selectivity flat
r(k) = mixed(ts(k), ti(k), ri(k), lb(k), rb(k), 0);
k = ts == 0 & ~both;    % selectivity sloped, emission flat
if isscalar(df), df = repmat(df, size(lb)); end
r(k) = mixed(rs(k), ri(k), ti(k), lb(k), rb(k), df(k));
gl = isnan(r);          % both sloped, or a mixed closed form that failed
if any(gl)
    r(gl) = gauss_legendre(lb(gl), rb(gl), rs(gl), ri(gl), ts(gl), ti(gl), df(gl));
end
end

function v = mixed(slope, init, other, l, rr, d)
% IntegrateMixedRegion. At 10 dB/decade (ex = 0) the closed form is 0/0;
% use its limit, the log of the band ratio (IFIRE falls back to
% Gauss-Legendre there, which gives NaN when the flat curve's section
% starts at its own 0 MHz point). Other NaN falls back to Gauss-Legendre,
% as in IFIRE.
ex = 1 - slope/10;
t1 = abs(l + d).^ex;
t2 = abs(rr + d).^ex;
ratio = abs((t2 - t1)./ex);
lim = abs(ex) < 1e-9;
if isscalar(d), d = repmat(d, size(l)); end
ratio(lim) = abs(log(abs(rr(lim) + d(lim))./abs(l(lim) + d(lim))));
v = -init - other + slope.*log10(abs(l + d)) + 10*log10(ratio);
end

function r = gauss_legendre(lb, rb, rs, ri, ts, ti, df)
% 5-point Gauss-Legendre in dB (IFIRE weights W_dB = 10*log10(w)),
% vectorized over sections (rows) and nodes (columns).
w_db = [-5.294069134, -5.69817321, -6.593846552, -8.255001599, -11.76060789];
x = [0.1488743990, 0.4333953941, 0.6794095683, 0.8650633667, 0.9739065285];
c = (lb + rb)/2;
h = (rb - lb)/2;
fp = c + h.*x;
fm = c - h.*x;
hp = -ts.*log10(fp./lb) - rs.*log10((fp + df)./(lb + df));
hm = -ts.*log10(fm./lb) - rs.*log10((fm + df)./(lb + df));
terms = w_db + 10*log10(10.^(hp/10) + 10.^(hm/10));
top = max(terms, [], 2);
r = top + 10*log10(sum(10.^((terms - top)/10), 2)) + 10*log10(h) - ri - ti;
end

function [t1, t2, i1, i2, r1, r2] = r1r2(del_f, cs, rx)
% R1R2: the chirp band on the selectivity curve and its end selectivities.
t1 = del_f - cs/2;
r1 = att_at(rx, t1);
i1 = find(rx.f > t1, 1);
if isempty(i1), i1 = numel(rx.f); end
t2 = del_f + cs/2;
r2 = att_at(rx, t2);
i2 = find(rx.f < t2, 1, "last");
if isempty(i2), i2 = 1; end
end

function bw = chirp_bandwidth(rx, pw, cs, t1, t2, i1, i2, r1, r2)
% CalcChirpPulseBandwidth.
r_min = min(r1, r2);
for i = i1+1:i2-1
    r_min = min(r_min, rx.a(i));
end
[fr1, fr2] = offsets_for_att(rx, r_min + 3);
prod2 = 2*rx.bw3*pw;
f2 = min(fr2, t2 + cs/prod2);
f1 = max(fr1, t1 - cs/prod2);
bw = min(cs, f2 - f1);
end
