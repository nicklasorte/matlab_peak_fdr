classdef test_fdr_ifire_rev1 < matlab.unittest.TestCase
    %TEST_FDR_IFIRE_REV1 Checks of the IFIRE average and peak IRL port.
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
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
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
            o = fdr_ifire_rev1(tf, ta, rf, ra, 0);
            testCase.verifyEqual(o.avg_irl_db, 10*log10(4), AbsTol=0.3);
            testCase.verifyEqual(o.otr_db, o.avg_irl_db, AbsTol=1e-12);
        end

        function symmetricCurvesGiveSymmetricIrl(testCase)
            df = [0.5 2 7]';
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [df; -df]);
            testCase.verifyEqual(o.avg_irl_db(1:3), o.avg_irl_db(4:6), AbsTol=1e-6);
            testCase.verifyTrue(all(diff(o.avg_irl_db(1:3)) > 0));
        end

        function energySplitAddsToTotal(testCase)
            % on + off energy equals the total power through the receiver:
            % IRL = Pnorm - 10*log10(on + off).
            df = [0.2 3 -3]';
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
            testCase.verifyEqual(o.tx_norm_power_db - 10*log10(o.on_energy + o.off_energy), o.avg_irl_db, AbsTol=1e-9);
        end

        function shortPulseAddsOnTuneRejection(testCase)
            % rx 3 dB bandwidth 1 MHz, pulse 1 us: Br*PW = 1 < 2, so
            % peak = average + OTR (floored at 0 dB).
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [0 2 10]', ...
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
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                waveform="radar", pulse_width_us=10, prf_pps=1000);
            testCase.verifyEqual(o.peak_irl_db(1), max(o.avg_irl_db(1), 0), AbsTol=1e-12);
            b = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [0.5; -0.5]);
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
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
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
            o = fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, [100; 200], ...
                tx_rolloff_db_dec=[120 120]);
            testCase.verifyGreaterThan(o.avg_irl_db(2), 130);
            testCase.verifyGreaterThan(o.avg_irl_db(2), o.avg_irl_db(1));
        end

        function badInputsError(testCase)
            testCase.verifyError(@() fdr_ifire_rev1([-1 1 2], [3 3 9], testCase.rx_f, testCase.rx_a, 0), "fdr337:ifireCurve");
            testCase.verifyError(@() fdr_ifire_rev1(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 0, ...
                waveform="radar"), "fdr337:ifireWaveform");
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
