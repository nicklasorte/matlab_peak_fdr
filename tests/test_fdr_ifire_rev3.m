classdef test_fdr_ifire_rev3 < matlab.unittest.TestCase
    %TEST_FDR_IFIRE_REV3 Checks of fdr_ifire_rev3 (peak FDR fixes).
    %   rev3 changes three things from rev2, found by checking rev2
    %   against the source papers (reviews/paper-check/):
    %   1. The chirp branch halves the on-tune energy only when
    %      spectral_bound is true (rev2 always halved it when Br*tau > 1).
    %   2. spectral_bound defaults to false (rev2: true).
    %   3. rise_time_us and fall_time_us set the chirp energy-ratio
    %      breakpoint 1/(pi*delta), delta = 2*rise*fall/(rise + fall)
    %      (JSC-TN-95-003 Eq. 3-9); default tau/10 each, as in rev2.
    %   Curves are synthetic.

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
        function averageMatchesRev2(testCase)
            % The fixes touch only peak FDR.
            df = (-20:2.5:20)';
            o3 = fdr_ifire_rev3(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
            o2 = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df);
            testCase.verifyEqual(o3.avg_irl_db, o2.avg_irl_db, AbsTol=1e-12);
            testCase.verifyEqual(o3.on_energy, o2.on_energy, RelTol=1e-12);
        end

        function ifireSettingsReproduceRev2(testCase)
            % spectral_bound=true with the default rise and fall times is
            % rev2 (the C# tool), for both waveforms.
            df = (-30:1.5:30)';
            for w = ["radar", "chirp"]
                o3 = fdr_ifire_rev3(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                    waveform=w, pulse_width_us=10, prf_pps=1000, chirp_shift_mhz=2, spectral_bound=true);
                o2 = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                    waveform=w, pulse_width_us=10, prf_pps=1000, chirp_shift_mhz=2);
                testCase.verifyEqual(o3.peak_irl_db, o2.peak_irl_db, "AbsTol", 1e-12, w);
            end
        end

        function radarDefaultHasNoHalving(testCase)
            % Default spectral_bound is false: rev2 with spectral_bound=false.
            df = (-30:1.5:30)';
            o3 = fdr_ifire_rev3(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                waveform="radar", pulse_width_us=10, prf_pps=1000);
            o2 = fdr_ifire_rev2(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                waveform="radar", pulse_width_us=10, prf_pps=1000, spectral_bound=false);
            testCase.verifyEqual(o3.peak_irl_db, o2.peak_irl_db, AbsTol=1e-12);
        end

        function chirpOffTuneFormulaWithoutHalving(testCase)
            % JSC-TN-95-003 Eq. 3-13 with amplitude addition (RADCOM
            % Eq. 4-33): peak = Pnorm - 10*log10((sqrt(E_on*Br*tau*q) +
            % sqrt(Pnorm*r_max))^2), q = R/(R + 1).
            % Br = 1 MHz, tau = 10 us, Bc = 2 MHz, df = 20 and 40 MHz. The
            % band edges df -+ 1 MHz lie past the selectivity curve's
            % 8 MHz end, where it rolls off at (70 - 20)/log10(8/0.8) =
            % 50 dB/decade. delta = tau/10 = 1 us, so 1/(pi*delta) =
            % 0.318 MHz < both edges: R = (|df_max|/|df_min|)^4.
            df = [20; 40];
            tau = 10; cs = 2; br = 1;
            o = fdr_ifire_rev3(testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                waveform="chirp", pulse_width_us=tau, prf_pps=1000, chirp_shift_mhz=cs);
            pn = 10^(o.tx_norm_power_db/10);
            for k = 1:2
                t1 = df(k) - cs/2; t2 = df(k) + cs/2;
                r = (t2/t1)^4;
                q = r/(r + 1);
                r_max = 10^(-(70 + 50*log10(t1/8))/10);
                expected = 10*log10(pn/(sqrt(o.on_energy(k)*br*tau*q) + sqrt(pn*r_max))^2);
                testCase.verifyEqual(o.peak_irl_db(k), expected, "AbsTol", 1e-9, sprintf("df = %g", df(k)));
            end
        end

        function chirpHalvingFollowsSpectralBound(testCase)
            % With spectral_bound=true the impulse term uses E_on/2, so the
            % peak FDR is higher off tune; on tune it doesn't change.
            df = [0; 20; 40];
            a = {testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                "waveform", "chirp", "pulse_width_us", 10, "prf_pps", 1000, "chirp_shift_mhz", 2};
            off = fdr_ifire_rev3(a{:}, spectral_bound=false);
            on = fdr_ifire_rev3(a{:}, spectral_bound=true);
            testCase.verifyEqual(on.peak_irl_db(1), off.peak_irl_db(1), AbsTol=1e-12);
            testCase.verifyGreaterThan(on.peak_irl_db(2:3), off.peak_irl_db(2:3));
        end

        function riseAndFallTimesCombine(testCase)
            % delta = 2*rise*fall/(rise + fall): rise 0.1 us and fall
            % 0.3 us act as 0.15 us each. Default (tau/10) equals giving
            % tau/10 explicitly.
            df = (3:3:30)';
            a = {testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, df, ...
                "waveform", "chirp", "pulse_width_us", 2, "prf_pps", 1000, "chirp_shift_mhz", 2};
            o_def = fdr_ifire_rev3(a{:});
            o_10 = fdr_ifire_rev3(a{:}, rise_time_us=0.2, fall_time_us=0.2);
            o_mix = fdr_ifire_rev3(a{:}, rise_time_us=0.1, fall_time_us=0.3);
            o_eq = fdr_ifire_rev3(a{:}, rise_time_us=0.15, fall_time_us=0.15);
            o_fast = fdr_ifire_rev3(a{:}, rise_time_us=0.01, fall_time_us=0.01);
            testCase.verifyEqual(o_def.peak_irl_db, o_10.peak_irl_db, AbsTol=1e-12);
            testCase.verifyEqual(o_mix.peak_irl_db, o_eq.peak_irl_db, AbsTol=1e-12);
            % A faster edge moves the 40 dB/decade breakpoint out, so
            % R_E is smaller for some separations: results must differ.
            testCase.verifyGreaterThan(max(abs(o_fast.peak_irl_db - o_def.peak_irl_db)), 0.01);
        end

        function badEdgeTimesError(testCase)
            a = {testCase.tx_f, testCase.tx_a, testCase.rx_f, testCase.rx_a, 5, ...
                "waveform", "chirp", "pulse_width_us", 2, "prf_pps", 1000};
            testCase.verifyError(@() fdr_ifire_rev3(a{:}, rise_time_us=0), "fdr337:ifireWaveform");
            testCase.verifyError(@() fdr_ifire_rev3(a{:}, fall_time_us=-1), "fdr337:ifireWaveform");
            testCase.verifyError(@() fdr_ifire_rev3(a{:}, rise_time_us=Inf), "fdr337:ifireWaveform");
        end

        function chirpPeakMatchesTimeDomainSimulation(testCase)
            % PFDRSIM-style simulation (JSC-TN-95-003 Table 4-1): a linear
            % FM trapezoidal pulse through a 4-pole Butterworth filter. rev2
            % is 5.2 and 5.3 dB high at these points (on-tune energy
            % halved); the paper's own model errors are about +-2 dB
            % (Table 4-6). Tolerance 3 dB.
            cases = [10 0.01 40 4 4 50;      % tau, rise, Bc, Br, np, df
                     1  0.01 50 10 4 60];
            for k = 1:size(cases, 1)
                c = num2cell(cases(k, :));
                [tau, rise, bc, br, np, df] = c{:};
                [sim, s_tx_f, s_tx_a, s_rx_f, s_rx_a] = pfdrsim(tau, rise, bc, br, np, df);
                o = fdr_ifire_rev3(s_tx_f, s_tx_a, s_rx_f, s_rx_a, df, waveform="chirp", ...
                    pulse_width_us=tau, prf_pps=1000, chirp_shift_mhz=bc, rise_time_us=rise, ...
                    fall_time_us=rise, tx_rolloff_db_dec=[40 40], rx_rolloff_db_dec=[20*np 20*np]);
                testCase.verifyEqual(o.peak_irl_db, sim, "AbsTol", 3, sprintf("case %d", k));
            end
        end

        function radarPeakMatchesTimeDomainSimulation(testCase)
            % Unmodulated pulse, Br*tau = 10, 4-pole Butterworth. rev2's
            % default (spectral_bound=true) is 2.1 and 2.5 dB high here;
            % without the halving the error is under 1 dB. Tolerance 1.5 dB.
            for df = [20 40]
                [sim, s_tx_f, s_tx_a, s_rx_f, s_rx_a] = pfdrsim(1, 0.01, 0, 10, 4, df);
                o = fdr_ifire_rev3(s_tx_f, s_tx_a, s_rx_f, s_rx_a, df, waveform="radar", ...
                    pulse_width_us=1, prf_pps=1000, tx_rolloff_db_dec=[40 40], rx_rolloff_db_dec=[80 80]);
                testCase.verifyEqual(o.peak_irl_db, sim, "AbsTol", 1.5, sprintf("df = %g", df));
            end
        end
    end
end

function [pfdr_sim, tx_f, tx_a, rx_f, rx_a] = pfdrsim(tau, rise, bc, br, np, df)
% Time-domain reference, base MATLAB (see reviews/paper-check/
% check_vs_pfdrsim.m). Times in us, frequencies in MHz. Returns the
% simulated peak FDR and the curves to give fdr_ifire_rev3: the monotone
% upper envelope of the pulse's energy spectrum, and the Butterworth
% selectivity.
fs = max(2^nextpow2(4*(df + bc + 5*br)), 64);
t = (0:1/fs:tau + 40/br)';
t_ext = tau + rise;
env = max(min(1, min(t/rise, (t_ext - t)/rise)), 0);
x0 = env.*exp(1j*2*pi*(-bc/2*t + bc/(2*tau)*t.^2));
n_fft = 2^nextpow2(numel(t)*8);
s = abs(fftshift(fft(x0, n_fft))).^2;
s = max(s, max(s)*1e-14);
f = (-n_fft/2:n_fft/2 - 1)'*fs/n_fft;
fo = unique([0; logspace(log10(2*fs/n_fft), log10(fs/4), 400)']);
e_pos = flipud(cummax(flipud(interp1(f, s, fo))));
e_neg = flipud(cummax(flipud(interp1(f, s, -fo))));
e0 = max(e_pos(1), e_neg(1));
tx_f = [-flipud(fo(2:end)); 0; fo(2:end)];
tx_a = -10*log10([flipud(e_neg(2:end)); e0; e_pos(2:end)]/e0);
tx_a(tx_a < 1e-6) = 0;
rx_f = tx_f;
rx_a = 10*log10(1 + (2*abs(rx_f)/br).^(2*np));
rx_a(rx_a < 1e-3) = 0;
n_sim = 2^nextpow2(2*numel(t));
fk = [0:n_sim/2 - 1, -n_sim/2:-1]'*fs/n_sim;
wc = 2*pi*br/2;
poles = wc*exp(1j*pi*(2*(1:np) + np - 1)/(2*np));
h = ones(n_sim, 1);
for p = poles
    h = h.*(-p)./(1j*2*pi*fk - p);
end
x = x0.*exp(1j*2*pi*df*t);
y = ifft(fft(x, n_sim).*h);
pfdr_sim = -20*log10(max(abs(y)));
end
