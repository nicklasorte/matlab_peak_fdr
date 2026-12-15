classdef test_fdr_ifire_rev2 < matlab.unittest.TestCase
    %TEST_FDR_IFIRE_REV2 Checks of the IFIRE average and peak IRL port.
    %   Curves are synthetic. The average IRL oracle integrates the IFIRE
    %   curve model (dB linear in log10 of the offset on each side, flat
    %   0 dB plateau, roll-off one decade past the outermost boundary) with
    %   integral(), written separately from the port.

    properties (Constant)
        tx_f = [-20 -2 -1.2 -1 0 1 1.2 2 20]
        tx_a = [60 20 3 0 0 0 3 20 60]
        rx_f = [-8 -0.8 -0.5 -0.4 0 0.4 0.5 0.8 8]
        rx_a = [70 20 3 0 0 0 3 20 70]
    end

    methods (TestClassSetup)
        function add_src(testCase)
            here = fileparts(mfilename("fullpath"));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(here, "..", "src")));
        end
    end

    methods (Test)
        function averageMatchesQuadratureOracle(testCase)
            % Gauss-Legendre and closed-form sections against integral():
            % the 5-point rule on smooth log-linear sections is accurate to
            % well under 0.05 dB.
            df = [0 0.3 1 2.5 6 15]';
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
            for k = 1:numel(df)
                ref = oracle_irl(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df(k));
                testCase.verifyEqual(o.avg_irl_db(k), ref, "AbsTol", 0.05, ...
                    sprintf("df = %g MHz", df(k)));
            end
        end

        function flatTopsGiveBandwidthRatio(testCase)
            % Steep (120 dB/decade-limited) flat-top curves: tx 0 dB over
            % +-2 MHz, rx 0 dB over +-0.5 MHz. On tune, IRL ~ 10*log10(4/1)
            % = 6.02 dB; skirts add a little power to both, so within 0.3 dB.
            tf = [-2.2 -2.02 -2 0 2 2.02 2.2]; ta = [60 3 0 0 0 3 60];
            rf = [-0.6 -0.505 -0.5 0 0.5 0.505 0.6]; ra = [60 3 0 0 0 3 60];
            o = fdr_ifire_rev2(tf, ta, rf, ra, 0);
            testCase.verifyEqual(o.avg_irl_db, 10*log10(4), AbsTol=0.3);
            testCase.verifyEqual(o.otr_db, o.avg_irl_db, AbsTol=1e-12);
        end

        function symmetricCurvesGiveSymmetricIrl(testCase)
            df = [0.5 2 7]';
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [df; -df]);
            testCase.verifyEqual(o.avg_irl_db(1:3), o.avg_irl_db(4:6), AbsTol=1e-6);
            testCase.verifyTrue(all(diff(o.avg_irl_db(1:3)) > 0));
        end

        function energySplitAddsToTotal(testCase)
            % on + off energy equals the total power through the receiver:
            % IRL = Pnorm - 10*log10(on + off).
            df = [0.2 3 -3]';
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
            testCase.verifyEqual(o.tx_norm_power_db - 10*log10(o.on_energy + o.off_energy), o.avg_irl_db, AbsTol=1e-9);
        end

        function shortPulseAddsOnTuneRejection(testCase)
            % rx 3 dB bandwidth 1 MHz, pulse 1 us: Br*PW = 1 < 2, so
            % peak = average + OTR (floored at 0 dB).
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [0 2 10]', ...
                waveform="radar", pulse_width_us=1, prf_pps=1000);
            testCase.verifyEqual(o.rx_bw3_mhz, 1, AbsTol=1e-12);
            testCase.verifyEqual(o.peak_irl_db, max(o.avg_irl_db + o.otr_db, 0), AbsTol=1e-12);
            testCase.verifyEqual(o.duty_cycle_in_db, 10*log10(1e-3), AbsTol=1e-12);
        end

        function longPulseUsesEnergySplit(testCase)
            % Br*PW = 1*10 = 10 >= 2. |df| <= 0.5 MHz: peak = average.
            % |df| > 0.5 MHz: peak = max(IRL(+-0.5 MHz),
            % Pnorm - 10*log10((sqrt(on/2*Br*PW/2) + sqrt(off))^2)).
            df = [0.4 3 -6]';
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                waveform="radar", pulse_width_us=10, prf_pps=1000);
            testCase.verifyEqual(o.peak_irl_db(1), max(o.avg_irl_db(1), 0), AbsTol=1e-12);
            b = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [0.5; -0.5]);
            for k = 2:3
                p_out = (sqrt(o.on_energy(k)/2*1*10/2) + sqrt(o.off_energy(k)))^2;
                v = 10*log10(10^(o.tx_norm_power_db/10)/p_out);
                floor_v = b.avg_irl_db(1 + (df(k) < 0));
                testCase.verifyEqual(o.peak_irl_db(k), max(max(floor_v, v), 0), AbsTol=1e-9);
            end
        end

        function chirpPeakCappedByDutyCycle(testCase)
            % Peak IRL never exceeds average IRL minus the input duty cycle
            % (CheckPeak4RadarWFs) and never goes below 0 dB.
            df = (0:2:30)';
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                waveform="chirp", pulse_width_us=50, prf_pps=1000, chirp_shift_mhz=2);
            testCase.verifyLessThanOrEqual(o.peak_irl_db, max(o.avg_irl_db - o.duty_cycle_in_db, 0) + 1e-12);
            testCase.verifyGreaterThanOrEqual(o.peak_irl_db, 0);
            testCase.verifyTrue(all(isfinite(o.peak_irl_db)));
        end

        function noSelectivityFloor(testCase)
            % No noise floor on either curve (the C# tool can floor a
            % selectivity curve at 80 dB; this library doesn't). The
            % emission rolls off at 120 dB/decade past 20 MHz, so at 200 MHz
            % its skirt is 60 + 120 = 180 dB down and the selectivity
            % dominates: 70 + 50*log10(200/8) = 139.9 dB at the emission's
            % passband. IRL at 200 MHz is therefore near 140 dB, above
            % 130 dB; with an 80 dB selectivity floor it would sit near 84 dB
            % (80 dB plus the bandwidth ratio).
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [100; 200], ...
                tx_rolloff_db_dec=[120 120]);
            testCase.verifyGreaterThan(o.avg_irl_db(2), 130);
            testCase.verifyGreaterThan(o.avg_irl_db(2), o.avg_irl_db(1));
        end

        function badInputsError(testCase)
            testCase.verifyError(@() fdr_ifire_rev2([-1 1 2], [3 3 9], testCase.rx_f, testCase.rx_a, 0), "fdr337:ifireCurve");
            testCase.verifyError(@() fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 0, ...
                waveform="radar"), "fdr337:ifireWaveform");
        end

        % ---- Red team review 2026-12-15 (reviews/red-team/2026-12-15-peak-fdr.md)

        function rt01_symmetricCurvesWithoutFlatPassband(testCase)
            % RT-01. Both curves symmetric about 0 MHz with a single 0 dB
            % point (no flat passband). By symmetry IRL(+df) = IRL(-df):
            % swap f -> -f in both integrals. The C# inserts the 0 dB
            % points (AddPoints2Curve(points, 0)) so its result is
            % symmetric. Expected: equal to 1e-6 dB.
            o = fdr_ifire_rev2([-10 -1 -0.5 0 0.5 1 10], [60 20 3 0 3 20 60], ...
                [-5 -0.5 -0.25 0 0.25 0.5 5], [60 20 3 0 3 20 60], [0.3; -0.3]);
            testCase.verifyEqual(o.avg_irl_db(1), o.avg_irl_db(2), AbsTol=1e-6);
        end

        function rt01_zeroDbPointsInserted(testCase)
            % RT-01. The 0 dB points come from the two innermost sloped
            % points on each side, in dB per decade (C#
            % DetermineDeltaFForZeroAttenuation). Receiver above: 3 dB at
            % 0.25 MHz, 20 dB at 0.5 MHz, slope 17/log10(2) = 56.47
            % dB/decade, so 0 dB at 0.25*10^(-3/56.47) = 0.25*0.8849 =
            % 0.2212 MHz. Emission: 3 dB at 0.5, 20 dB at 1: 0 dB at
            % 0.4424 MHz.
            % With flat 0 dB passbands written out, the result must match.
            df = [0; 0.3; -0.3; 2];
            o = fdr_ifire_rev2([-10 -1 -0.5 0 0.5 1 10], [60 20 3 0 3 20 60], ...
                [-5 -0.5 -0.25 0 0.25 0.5 5], [60 20 3 0 3 20 60], df);
            zt = 0.5*10^(-3/(17/log10(2)));
            zr = 0.25*10^(-3/(17/log10(2)));
            p = fdr_ifire_rev2([-10 -1 -0.5 -zt 0 zt 0.5 1 10], [60 20 3 0 0 0 3 20 60], ...
                [-5 -0.5 -0.25 -zr 0 zr 0.25 0.5 5], [60 20 3 0 0 0 3 20 60], df);
            testCase.verifyEqual(zt, 0.4424, AbsTol=1e-4);
            testCase.verifyEqual(o.avg_irl_db, p.avg_irl_db, AbsTol=1e-9);
        end

        function rt02_deltaFSign(testCase)
            % RT-02. delta_f = transmitter tuned frequency minus receiver
            % tuned frequency (curve offsets are frequency minus tuned
            % frequency, and the receiver curve is read at f + delta_f).
            % Transmitter flat 0 dB over +-0.1 MHz. Receiver 0 dB over
            % +-0.5 MHz; lower skirt 20 dB at -1 MHz and 40 dB at -10 MHz
            % (20 dB/decade); upper skirt 60 dB at +1 MHz and 100 dB at
            % +10 MHz (40 dB/decade).
            % Receiver tuned 5 MHz ABOVE the transmitter: delta_f = -5;
            % the emission sits at receiver offset -5 MHz, on the lower
            % skirt: 20 + 20*log10(5) = 33.98 dB.
            % Receiver 5 MHz BELOW: delta_f = +5; upper skirt:
            % 60 + 40*log10(5) = 87.96 dB. The 0.2 MHz-wide emission moves
            % each by < 0.5 dB.
            tf = [-0.2 -0.11 -0.1 0 0.1 0.11 0.2]; ta = [60 3 0 0 0 3 60];
            rf = [-10 -1 -0.6 -0.5 0 0.5 0.6 1 10]; ra = [40 20 3 0 0 0 3 60 100];
            o = fdr_ifire_rev2(tf, ta, rf, ra, [-5; 5]);
            testCase.verifyEqual(o.avg_irl_db, [20 + 20*log10(5); 60 + 40*log10(5)], AbsTol=0.5);
        end

        function rt03_tenDbPerDecadeSlopeIsFinite(testCase)
            % RT-03. A 10 dB/decade roll-off makes 1 - slope/10 = 0 in the
            % closed forms; the integral is finite (x^-1 over a band gives
            % the log of the band ratio). Expected: finite, and within
            % 0.01 dB of the 10.0001 dB/decade result (continuity).
            rf = testCase.rx_f; ra = testCase.rx_a; tf = testCase.tx_f; ta = testCase.tx_a;
            o = fdr_ifire_rev2(tf, ta, rf, ra, [0; 5], tx_rolloff_db_dec=[10 10]);
            ref = fdr_ifire_rev2(tf, ta, rf, ra, [0; 5], tx_rolloff_db_dec=[10.0001 10.0001]);
            testCase.verifyTrue(all(isfinite(o.avg_irl_db)));
            testCase.verifyEqual(o.avg_irl_db, ref.avg_irl_db, AbsTol=0.01);
        end

        function rt03_tenDbPerDecadeSegmentIsFinite(testCase)
            % RT-03. Same for an interior emission segment rising 10 dB in
            % one decade (20 dB at 2 MHz to 30 dB at 20 MHz).
            ta = [30 20 3 0 0 0 3 20 30];
            o = fdr_ifire_rev2(testCase.tx_f, ta, testCase.rx_f, testCase.rx_a, [0; 5]);
            ref = fdr_ifire_rev2(testCase.tx_f, [30.0001 20 3 0 0 0 3 20 30.0001], testCase.rx_f, testCase.rx_a, [0; 5]);
            testCase.verifyTrue(all(isfinite(o.avg_irl_db)));
            testCase.verifyEqual(o.avg_irl_db, ref.avg_irl_db, AbsTol=0.01);
        end

        function rt05_badRolloffAndChirpShiftError(testCase)
            % RT-05. Roll-offs must be positive dB/decade; a NaN chirp shift
            % is a waveform error.
            rf = testCase.rx_f; ra = testCase.rx_a; tf = testCase.tx_f; ta = testCase.tx_a;
            testCase.verifyError(@() fdr_ifire_rev2(tf, ta, rf, ra, 0, tx_rolloff_db_dec=[-20 -20]), "fdr337:ifireCurve");
            testCase.verifyError(@() fdr_ifire_rev2(tf, ta, rf, ra, 0, rx_rolloff_db_dec=[0 20]), "fdr337:ifireCurve");
            testCase.verifyError(@() fdr_ifire_rev2(tf, ta, rf, ra, 0, waveform="chirp", ...
                pulse_width_us=10, prf_pps=1000, chirp_shift_mhz=NaN), "fdr337:ifireWaveform");
        end

        function rt04_onOffSplitAtMidpoint(testCase)
            % RT-04 (on/off swap). Flat tops: tx 0 dB over +-2 MHz, rx
            % 0 dB over +-0.5 MHz, steep skirts. At df = 5 MHz the receiver
            % passband sits at -5 MHz in the transmitter frame; the
            % midpoint is (0.5 - 5 - 2)/2 = -3.25 MHz. Below it (on-tune)
            % the receiver passband collects the emission skirt about
            % 103 dB down; above it (off-tune) the emission passband meets
            % the receiver skirt about 144 dB down. So on/off is about
            % 10^4; expect on > 10*off.
            tf = [-2.2 -2.02 -2 0 2 2.02 2.2]; ta = [60 3 0 0 0 3 60];
            rf = [-0.6 -0.505 -0.5 0 0.5 0.505 0.6]; ra = [60 3 0 0 0 3 60];
            o = fdr_ifire_rev2(tf, ta, rf, ra, 5);
            testCase.verifyGreaterThan(o.on_energy, 10*o.off_energy);
        end

        function rt04_energySplitFoundAtEveryOffset(testCase)
            % RT-04 (midpoint tolerance). The midpoint is a section
            % boundary at every separation, so the split must be found
            % (finite, nonnegative, summing to the total) even when the
            % shifted boundary differs from the midpoint by rounding.
            df = [(0.1:0.1:3)'; -(0.1:0.1:3)'];
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
            testCase.verifyTrue(all(isfinite(o.on_energy) & isfinite(o.off_energy)));
            testCase.verifyGreaterThanOrEqual([o.on_energy; o.off_energy], 0);
        end

        function rt04_chirpPeakFlooredAtZero(testCase)
            % RT-04 (0 dB floor). Chirp shift 5 MHz, much wider than the
            % 1 MHz receiver: on tune, peak = avg + 10*log10(max(1/(Br*tau),
            % Bout/Bc)) with avg = 3.88 dB and Bout/Bc about 1/5, which is
            % below 0 dB before the floor. Expected exactly 0 dB.
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 0, ...
                waveform="chirp", pulse_width_us=100, prf_pps=1000, chirp_shift_mhz=5);
            testCase.verifyEqual(o.peak_irl_db, 0, AbsTol=1e-12);
        end

        function rt04_chirpOffTuneFormula(testCase)
            % RT-04 (breakpoint, ratio exponent). Chirp: Bc = 2 MHz,
            % tau = 1 us, Br = 1 MHz (3 dB points at +-0.5 MHz), so
            % Br*tau = 1 (on-tune energy not halved). df = 3 MHz is
            % off-tune (> (Br + Bc)/2 = 1.5 MHz). Chirp band on the
            % receiver curve: 2 to 4 MHz, on the 50 dB/decade skirt from
            % 20 dB at 0.8 MHz: r1 = 20 + 50*log10(2/0.8) = 39.90 dB,
            % r2 = 20 + 50*log10(4/0.8) = 54.95 dB. Rise time tau/10 =
            % 0.1 us, breakpoint 1/(pi*0.1) = 3.183 MHz: dfMin = 2 is
            % below it, dfMax = 4 above, so ratio = 4^4/(3.183^2*2^2) =
            % 6.32 and q = ratio/(ratio + 1). Peak =
            % Pnorm - 10*log10((sqrt(E_on*Br*tau*q) + sqrt(Pnorm*10^(-r1/10)))^2),
            % which is above the edge value (avg IRL at 1.5 MHz - 0 dB) and
            % below the duty-cycle cap.
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 3, ...
                waveform="chirp", pulse_width_us=1, prf_pps=1000, chirp_shift_mhz=2);
            bp = 1/(pi*0.1);
            ratio = 4^4/(bp^2*2^2);
            q = ratio/(ratio + 1);
            r1 = 20 + 50*log10(2/0.8);
            pn = 10^(o.tx_norm_power_db/10);
            expected = 10*log10(pn/(sqrt(o.on_energy*1*1*q) + sqrt(pn*10^(-r1/10)))^2);
            testCase.verifyEqual(o.peak_irl_db, expected, AbsTol=1e-9);
        end

        function rt04_chirpEdgeAdjustment(testCase)
            % RT-04 (edge adjustment, on-tune halving). Bc = 2 MHz,
            % tau = 10 us, Br = 1 MHz. Edge value at del_f = 1.5 MHz:
            % chirp band 0.5 to 2.5 MHz, lowest selectivity 3 dB at 0.5 MHz,
            % so the band is read 3 dB higher, at 6 dB: offsets -0.5433
            % and +0.5433 MHz (83.29 dB/decade segment from 3 dB at 0.5 MHz
            % to 20 dB at 0.8 MHz). With Bc/(2*Br*tau) = 0.1 MHz:
            % f2 = min(0.5433, 2.5 + 0.1) = 0.5433, f1 = max(-0.5433,
            % 0.5 - 0.1) = 0.4, Bout = 0.1433 MHz, Bout/Bc = 0.0717 <
            % 1/(Br*tau) = 0.1, so the edge value is avg(1.5) - 10 dB.
            % At df = 1.6 MHz (off-tune): band 0.6 to 2.6 MHz,
            % r1 = 3 + 83.29*log10(0.6/0.5) = 9.595 dB, breakpoint
            % 1/(pi*1) = 0.318 MHz < 0.6, ratio = (2.6/0.6)^4,
            % on-tune energy halved (Br*tau = 10 > 1). Expected:
            % max(edge, formula).
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 1.6, ...
                waveform="chirp", pulse_width_us=10, prf_pps=1000, chirp_shift_mhz=2);
            n = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 1.5);
            edge = n.avg_irl_db - 10;
            s = 17/log10(0.8/0.5);
            r1 = 3 + s*log10(0.6/0.5);
            ratio = (2.6/0.6)^4;
            q = ratio/(ratio + 1);
            pn = 10^(o.tx_norm_power_db/10);
            formula = 10*log10(pn/(sqrt(o.on_energy/2*1*10*q) + sqrt(pn*10^(-r1/10)))^2);
            testCase.verifyEqual(o.peak_irl_db, max(edge, formula), AbsTol=1e-9);
            testCase.verifyLessThan(o.peak_irl_db, n.avg_irl_db - 5);
        end

        function rt04_radarBoundaryBrTauTwo(testCase)
            % RT-04 (threshold). Br = 1 MHz, tau = 2 us: Br*tau = 2 is not
            % below 2, so the energy rule applies and on tune (|df| <=
            % Br/2) peak equals average, not average + OTR.
            o = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 0, ...
                waveform="radar", pulse_width_us=2, prf_pps=1000);
            testCase.verifyEqual(o.peak_irl_db, o.avg_irl_db, AbsTol=1e-12);
        end

        function vectorizedMatchesRev1(testCase)
            % Regression: on flat-passband curves with no 10 dB/decade
            % slope, rev2 changes nothing in rev1's results (its fixes
            % don't apply), so average and peak IRL must match rev1.
            df = (-40:0.5:40)';
            for wf = ["none", "radar", "chirp"]
                a = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                    waveform=wf, pulse_width_us=10, prf_pps=1000, chirp_shift_mhz=2);
                b = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                    waveform=wf, pulse_width_us=10, prf_pps=1000, chirp_shift_mhz=2);
                testCase.verifyEqual(b.avg_irl_db, a.avg_irl_db, AbsTol=1e-9);
                testCase.verifyEqual(b.peak_irl_db, a.peak_irl_db, AbsTol=1e-9);
                testCase.verifyEqual(b.on_energy, a.on_energy, RelTol=1e-9);
            end
        end
    end
end

% -------------------------------------------------------------------------
function irl = oracle_irl(tf, ta, rf, ra, df)
% IFIRE curve model integrated with integral(); roll-offs from the two
% outermost points (all below 120 dB/decade here).
b = unique([tf(:); rf(:) - df]);
lo = 10*b(1); hi = 10*b(end);
pt = @(f) 10.^(-model(tf, ta, f)/10);
hr = @(f) 10.^(-model(rf, ra, f + df)/10);
wp = b(b > lo & b < hi)';
num = integral(@(f) pt(f), 10*tf(1), 10*tf(end), Waypoints=tf, RelTol=1e-10, AbsTol=1e-14);
den = integral(@(f) pt(f).*hr(f), lo, hi, Waypoints=wp, RelTol=1e-10, AbsTol=1e-14);
irl = 10*log10(num) - 10*log10(den);
end

function att = model(f0, a0, f)
% dB linear in log10(|f|) between neighbours on the same side; flat where
% the neighbour is 0 MHz (plateaus here are 0 dB); end slopes continue.
att = zeros(size(f));
for k = 1:numel(f)
    x = f(k);
    if x == 0
        att(k) = 0;
        continue
    end
    if x > 0
        g = f0(f0 > 0); ga = a0(f0 > 0);
    else
        g = -fliplr(f0(f0 < 0)); ga = fliplr(a0(f0 < 0));
    end
    ax = abs(x);
    if ax <= g(1)
        att(k) = ga(1);
    elseif ax >= g(end)
        s = (ga(end) - ga(end-1))/log10(g(end)/g(end-1));
        att(k) = ga(end) + s*log10(ax/g(end));
    else
        i = find(ax <= g, 1);
        att(k) = ga(i-1) + (ga(i) - ga(i-1))*log10(ax/g(i-1))/log10(g(i)/g(i-1));
    end
end
end
