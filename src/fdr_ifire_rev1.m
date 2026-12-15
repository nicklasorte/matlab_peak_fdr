function out = fdr_ifire_rev1(tx_f_mhz, tx_att_db, rx_f_mhz, rx_att_db, delta_f_mhz, opts)
%FDR_IFIRE_REV1 Average and peak interference rejection loss (IRL), IFIRE method.
%
%   SUPERSEDED by fdr_ifire_rev2 (December 15, 2026). rev2 adds IFIRE's
%   0 dB and 3 dB point insertion for curves without a flat passband, the
%   10 dB/decade limit, stricter input checks, and vectorization (about
%   6 to 8 times faster). Its help text also corrects the sign of
%   delta_f: rev1's code reads the selectivity curve at f + delta_f, so
%   delta_f is the transmitter minus the receiver tuned frequency, not
%   the receiver minus the transmitter as written below. Kept unchanged
%   for reproducibility.
%
%   out = fdr_ifire_rev1(tx_f_mhz, tx_att_db, rx_f_mhz, rx_att_db,
%       delta_f_mhz, Name=Value)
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
%   delta_f_mhz          Separations (MHz), signed: receiver tuned
%                        frequency minus transmitter tuned frequency, as
%                        IFIRE uses them.
%
%   NAME-VALUE OPTIONS
%   waveform         "none" (default: average only, peak = average),
%                    "radar" (unmodulated pulse), or "chirp" (linear FM).
%   pulse_width_us   Pulse width (us). Needed for radar and chirp.
%   prf_pps          Pulse repetition frequency (pulses per second).
%   chirp_shift_mhz  Chirp frequency shift (MHz); 0 or less uses the
%                    emission 3 dB bandwidth, as IFIRE does.
%   spectral_bound   true (default, as IFIRE's IRCAS driver sets it):
%                    halve the on-tune energy in the radar peak formula.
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
%   No noise floor: neither curve is floored (the C# tool can floor a
%   selectivity curve at 80 dB); past its last point each curve keeps
%   falling at its roll-off. Not ported: the phase-coded, Barker, digital, PSK, MSK
%   and CPFSK waveforms, and the effective duty cycle tables, which don't
%   change IRL. IFIRE finds a 3 dB bandwidth by its own interpolation
%   (CalcBW3dB); this port uses the curve points and the roll-offs
%   (DetermineOffsetFreqsForAttenuation), which agree when the 3 dB points
%   are on the curve. Pass curves with their 3 dB points.
%
%   Example
%     o = fdr_ifire_rev1([-10 -1 -0.5 0 0.5 1 10], [60 20 3 0 3 20 60], ...
%         [-5 -0.5 -0.25 0 0.25 0.5 5], [60 20 3 0 3 20 60], 0:1:20, ...
%         waveform="radar", pulse_width_us=1, prf_pps=1000);
%
%   See also setup_peak_fdr_rev1, fdr_sm337_vec_rev1 (FDR_itu_337).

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
    opts.spectral_bound (1,1) logical = true
    opts.tx_rolloff_db_dec (1,:) double = []
    opts.rx_rolloff_db_dec (1,:) double = []
end

tx = make_curve(tx_f_mhz, tx_att_db, opts.tx_rolloff_db_dec, true, "tx");
rx = make_curve(rx_f_mhz, rx_att_db, opts.rx_rolloff_db_dec, false, "rx");

n = numel(delta_f_mhz);
avg = NaN(n, 1);
on_e = NaN(n, 1);
off_e = NaN(n, 1);
for k = 1:n    % per-separation sections; built-ins considered: integral (adaptive, not IFIRE's fixed rule)
    [avg(k), on_e(k), off_e(k)] = avg_irl(tx, rx, delta_f_mhz(k));
end
otr = avg_irl(tx, rx, 0);

out = struct(delta_f_mhz=delta_f_mhz, avg_irl_db=avg, peak_irl_db=avg, otr_db=otr, ...
    on_energy=on_e, off_energy=off_e, tx_bw3_mhz=tx.bw3, rx_bw3_mhz=rx.bw3, ...
    tx_norm_power_db=tx.pnorm, duty_cycle_in_db=0, ...
    tx_rolloff_db_dec=[tx.left_roll tx.right_roll], rx_rolloff_db_dec=[rx.left_roll rx.right_roll]);
if opts.waveform == "none"
    return
end
if ~(isfinite(opts.pulse_width_us) && opts.pulse_width_us > 0 && isfinite(opts.prf_pps) && opts.prf_pps > 0)
    error("fdr337:ifireWaveform", "Waveform %s needs pulse_width_us and prf_pps above 0.", opts.waveform);
end
pw = opts.pulse_width_us;
duty_db = 10*log10(pw*opts.prf_pps/1e6);
out.duty_cycle_in_db = duty_db;
br = rx.bw3;
pnorm_w = 10^(tx.pnorm/10);
peak = avg;

if opts.waveform == "radar"
    bw2_pos = avg_irl(tx, rx, br/2);
    bw2_neg = avg_irl(tx, rx, -br/2);
    if br*pw < 2
        peak = avg + otr;
    else
        for k = 1:n
            df = delta_f_mhz(k);
            if abs(df) > 0.5*br
                on = max(on_e(k), 1e-36);
                off = max(off_e(k), 1e-36);
                if opts.spectral_bound
                    on = on/2;
                end
                p_out = (sqrt(on*br*pw/2) + sqrt(off))^2;
                peak(k) = max(ifelse(df < 0, bw2_neg, bw2_pos), 10*log10(pnorm_w/p_out));
            end
        end
    end
else    % chirp
    cs = opts.chirp_shift_mhz;
    if cs <= 0
        cs = tx.bw3;
    end
    del_f = (br + cs)/2;
    bw2_pos = avg_irl(tx, rx, del_f);
    bw2_neg = avg_irl(tx, rx, -del_f);
    [t1, t2, i1, i2, r1, r2] = r1r2(del_f, cs, rx);
    adj = 10*log10(max(1/(br*pw), chirp_bandwidth(rx, pw, cs, t1, t2, i1, i2, r1, r2)/cs));
    bw2_pos = bw2_pos + adj;
    bw2_neg = bw2_neg + adj;
    for k = 1:n
        df = delta_f_mhz(k);
        [t1, t2, i1, i2, r1, r2] = r1r2(df, cs, rx);
        if abs(df) <= (br + cs)/2
            cbw = chirp_bandwidth(rx, pw, cs, t1, t2, i1, i2, r1, r2);
            peak(k) = avg(k) + 10*log10(max(1/(br*pw), cbw/cs));
        else
            df_max = max(abs(t1), abs(t2));
            df_min = min(abs(t1), abs(t2));
            bp = 1/(pi*pw/10);
            if df_min <= bp && df_max <= bp
                ratio = (df_max/df_min)^2;
            elseif df_min <= bp && df_max > bp
                ratio = df_max^4/(bp^2*df_min^2);
            else
                ratio = (df_max/df_min)^4;
            end
            q = ratio/(ratio + 1);
            r_max = max(10^(-r1/10), 10^(-r2/10));
            on = max(on_e(k), 1e-36);
            if br*pw > 1
                on = on/2;
            end
            p_out = (sqrt(on*br*pw*q) + sqrt(pnorm_w*r_max))^2;
            peak(k) = max(ifelse(df < 0, bw2_neg, bw2_pos), 10*log10(pnorm_w/p_out));
        end
    end
    peak = min(peak, avg - duty_db);    % CheckPeak4RadarWFs
end
out.peak_irl_db = max(peak, 0);
end

% =========================================================================
function c = make_curve(f, a, roll, is_tx, name)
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
c = struct(f=f, a=a);
if isempty(roll)    % CalcRolloffs: outer two points, at most 120 dB/decade
    roll = [min(120, abs((a(1) - a(2))/log10(f(1)/f(2)))), ...
        min(120, abs((a(end) - a(end-1))/log10(f(end)/f(end-1))))];
end
if numel(roll) ~= 2 || any(~isfinite(roll))
    error("fdr337:ifireCurve", "The %s roll-off must be [left right] in dB/decade.", name);
end
c.left_roll = roll(1);
c.right_roll = roll(2);
c.slopes = sector_slopes(c);
[fn, fp] = offsets_for_att(c, 3);
c.bw3 = fp - fn;
if ~(isfinite(c.bw3) && c.bw3 > 0)
    error("fdr337:ifireCurve", "The %s curve has no 3 dB bandwidth.", name);
end
c.pnorm = NaN;
if is_tx
    c.pnorm = norm_power(c);
end
end

function s = sector_slopes(c)
% DetermineSectorSlopes: dB per decade between points; 0 where the level
% doesn't change or the segment touches or crosses 0 MHz.
n = numel(c.f);
s = zeros(n + 1, 1);
s(1) = c.left_roll;
s(end) = c.right_roll;
for i = 1:n-1
    num = c.a(i+1) - c.a(i);
    ratio = c.f(i+1)/c.f(i);
    if num ~= 0 && ratio > 0 && isfinite(ratio)
        s(i+1) = num/log10(ratio);
    end
end
end

function p = norm_power(c)
% DetermineXmtrNormalizedPower: linear power under the emission curve,
% one decade past each end.
f = c.f; a = c.a; s = c.slopes;
e = 0.1*s(1);
coef = abs(f(1))^e*10^(-0.1*a(1))/(1 - e);
p = coef*((-10*f(1))^(1 - e) - (-f(1))^(1 - e));
for i = 1:numel(f)-1
    if s(i+1) == 0
        p = p + 10^(-0.1*a(i))*(f(i+1) - f(i));
    else
        p = p + integrate_region(s(i+1), a(i), f(i), f(i+1));
    end
end
e = 0.1*s(end);
coef = f(end)^e*10^(-0.1*a(end))/(1 - e);
p = p + coef*((10*f(end))^(1 - e) - f(end)^(1 - e));
p = 10*log10(p);
end

function r = integrate_region(slope, init, lb, rb)
ex = 1 - slope/10;
t1 = abs(lb)^ex;
t2 = abs(rb)^ex;
r = 0;
if isfinite(t1) && isfinite(t2)
    v = -init + slope*log10(abs(lb)) + 10*log10(abs((t2 - t1)/ex));
    r = 10^(v/10);
end
end

function att = att_at(c, x)
% DetermineAttenuationForOffsetFreq.
f = c.f; a = c.a; s = c.slopes; n = numel(f);
if x < f(1)
    att = a(1) + log10(x/f(1))*s(1);
elseif x == f(1)
    att = a(1);
elseif x == f(n)
    att = a(n);
elseif x > f(n)
    att = a(n) + log10(x/f(n))*s(end);
else
    i = find(x <= f, 1);
    if x == f(i) || a(i) == a(i-1)
        att = a(i);
    elseif f(i-1) == 0
        att = a(i-1);
    elseif x == 0
        att = (a(i-1) + a(i))/2;
    else
        att = a(i-1);
        ratio = x/f(i-1);
        if ratio > 0
            att = att + log10(ratio)*s(i);
        end
    end
end
end

function s = slope_at(c, x)
% DetermineSlopeForOffsetFreq.
if x < c.f(1)
    s = c.slopes(1);
elseif x > c.f(end)
    s = c.slopes(end);
else
    s = c.slopes(max(2, find(x <= c.f, 1)));
end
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

function [irl, on_e, off_e] = avg_irl(tx, rx, df)
% AvgIRL.CalculateAvgIRL for one separation.
[rxm, mid] = add_midpoint(rx, tx.bw3, df);
b = unique([tx.f; rxm.f - df]);    % sorted, distinct
nb = numel(b);
total = -Inf;
low = NaN;
for k = 0:nb
    if k == 0    % left decade
        lb = 10*b(1); rb = b(1);
        rs = rxm.left_roll; ts = tx.left_roll;
    elseif k == nb    % right decade
        lb = b(nb); rb = 10*b(nb);
        rs = rxm.right_roll; ts = tx.right_roll;
    else
        lb = b(k); rb = b(k+1);
        m = (lb + rb)/2;
        rs = slope_at(rxm, m + df); ts = slope_at(tx, m);
    end
    ri = att_at(rxm, lb + df);
    ti = att_at(tx, lb);
    total = add_db(total, integrate_section(lb, rb, rs, ri, ts, ti, df));
    if abs(rb - mid) < 1e-4
        low = total;
    end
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

function r = integrate_section(lb, rb, rs, ri, ts, ti, df)
% IntegrationSectionData.IntegrateSection: dB of the linear integral of
% the emission times the selectivity over [lb, rb].
if ts == 0 && rs == 0
    r = 10*log10(rb - lb) - ti - ri;
elseif rs == 0
    r = mixed(ts, ti, ri, lb, rb, 0);
elseif ts == 0
    r = mixed(rs, ri, ti, lb, rb, df);
else
    r = gauss_legendre(lb, rb, rs, ri, ts, ti, df);
end
    function v = mixed(slope, init, other, l, rr, d)
        ex = 1 - slope/10;
        t1 = abs(l + d)^ex;
        t2 = abs(rr + d)^ex;
        v = -init - other + slope*log10(abs(l + d)) + 10*log10(abs((t2 - t1)/ex));
        if isnan(v) || ~isreal(v)
            v = gauss_legendre(lb, rb, rs, ri, ts, ti, df);
        end
    end
end

function r = gauss_legendre(lb, rb, rs, ri, ts, ti, df)
% 5-point Gauss-Legendre in dB (IFIRE weights W_dB = 10*log10(w)).
w_db = [-5.294069134, -5.69817321, -6.593846552, -8.255001599, -11.76060789];
x = [0.1488743990, 0.4333953941, 0.6794095683, 0.8650633667, 0.9739065285];
c = (lb + rb)/2;
h = (rb - lb)/2;
hp = @(fq) -ts*log10(fq/lb) - rs*log10((fq + df)/(lb + df));
s = -Inf;
for i = 1:5
    s = add_db(s, w_db(i) + add_db(hp(c + h*x(i)), hp(c - h*x(i))));
end
r = s + 10*log10(h) - ri - ti;
end

function s = add_db(a, b)
% Power sum of two dB values; -Inf is no power.
m = max(a, b);
if m == -Inf
    s = -Inf;
else
    s = m + 10*log10(10^((a - m)/10) + 10^((b - m)/10));
end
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
if r1 < r2
    r_min = r1;
else
    r_min = r2;
end
for i = i1+1:i2-1
    r_min = min(r_min, rx.a(i));
end
[fr1, fr2] = offsets_for_att(rx, r_min + 3);
prod2 = 2*rx.bw3*pw;
f2 = min(fr2, t2 + cs/prod2);
f1 = max(fr1, t1 - cs/prod2);
bw = min(cs, f2 - f1);
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end
