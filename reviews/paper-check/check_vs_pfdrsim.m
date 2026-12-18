% CHECK_VS_PFDRSIM  Compare fdr_ifire_rev2 with a time-domain simulation.
%
%   Reproduces the PFDRSIM simulation of JSC-TN-95-003 (Benoit and
%   Wheeler, 1995), Table 4-1: a trapezoidal pulse, unmodulated or linear
%   FM, through an np-pole Butterworth filter. The simulated FDR and peak
%   FDR are the reference. It compares fdr_ifire_rev2 (default options,
%   as the C# tool) and fdr_ifire_rev3 (default options, with the pulse's
%   rise and fall times).
%
%   Base MATLAB only. The analog Butterworth filter is applied in the
%   frequency domain from its poles (no Signal Processing Toolbox).
%
%   The emission curve given to fdr_ifire_rev2 is the monotone upper
%   envelope of the simulated pulse's energy spectrum: a spectral bound,
%   as ECAC-TN-86-007 Figure 4-3 and FDRCAL use. The selectivity curve
%   is the Butterworth magnitude, 10*log10(1 + (2f/Br)^(2*np)).
%
%   All cases use made-up, generic parameters taken from the test grids
%   in JSC-TN-95-003 Tables 4-3, 4-5, and 4-6. Row 1 repeats Table 4-3,
%   so the simulation can be checked against the paper's PFDRSIM column.
%
%   Run from the repository root after setup_peak_fdr_rev1.

cases = { ...
    % name             tau_us rise_us Bc_MHz Br_MHz np  separations (MHz, pulse center)
    "R Brt=4 (T4-3)",  4,     0.4,    0,     1,     6,  [0.5 1 1.5 2 2.5 3];
    "R Brt=1",         1,     0.1,    0,     1,     6,  [0.5 1 2 5 15];
    "R Brt=2",         2,     0.01,   0,     1,     4,  [0.5 1 2 4 8];
    "R Brt=10",        1,     0.01,   0,     10,    4,  [5 7 10 20 40 70];
    "R Brt=40",        4,     0.01,   0,     10,    4,  [5 7 10 20 50];
    "C Brt=2 Bc=3",    2,     0.01,   3,     1,     4,  [2 3 5 10 30];
    "C Brt=4 Bc=6",    4,     0.01,   6,     1,     6,  [3.5 5 10 20 40];
    "C Brt=40 Bc=40",  10,    0.01,   40,    4,     4,  [22 30 50 100];
    "C Brt=10 Bc=50",  1,     0.01,   50,    10,    4,  [30 40 60 100]};

rows = cell(0, 8);
for c = 1:size(cases, 1)
    [name, tau, rise, bc, br, np, dfs] = cases{c, :};
    fs = max(2^nextpow2(4*(max(dfs) + bc + 5*br)), 64);   % sample rate (MHz)
    t = (0:1/fs:tau + 40/br)';                             % time (us)
    t_ext = tau + rise;
    env = max(min(1, min(t/rise, (t_ext - t)/rise)), 0);
    x0 = env.*exp(1j*2*pi*(-bc/2*t + bc/(2*tau)*t.^2));    % chirp centered on 0 MHz

    % Emission curve: monotone upper envelope of the energy spectrum.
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

    % Analog Butterworth low-pass (cutoff Br/2) applied in the frequency
    % domain, zero-padded so the convolution is linear.
    n_sim = 2^nextpow2(2*numel(t));
    fk = [0:n_sim/2 - 1, -n_sim/2:-1]'*fs/n_sim;
    wc = 2*pi*br/2;
    poles = wc*exp(1j*pi*(2*(1:np) + np - 1)/(2*np));
    h = ones(n_sim, 1);
    for p = poles
        h = h.*(-p)./(1j*2*pi*fk - p);
    end

    waveform = "radar";
    if bc > 0
        waveform = "chirp";
    end
    for df = dfs
        x = x0.*exp(1j*2*pi*df*t);
        y = ifft(fft(x, n_sim).*h);
        pfdr_sim = -20*log10(max(abs(y)));
        fdr_sim = 10*log10(sum(abs(x).^2)/sum(abs(y).^2));
        args = {"waveform", waveform, "pulse_width_us", tau, "prf_pps", 1000, ...
            "chirp_shift_mhz", bc, "tx_rolloff_db_dec", [40 40], ...
            "rx_rolloff_db_dec", [20*np 20*np]};
        o_on = fdr_ifire_rev2(tx_f, tx_a, rx_f, rx_a, df, args{:});
        o_off = fdr_ifire_rev2(tx_f, tx_a, rx_f, rx_a, df, args{:}, "spectral_bound", false);
        o_3 = fdr_ifire_rev3(tx_f, tx_a, rx_f, rx_a, df, args{:}, "rise_time_us", rise, "fall_time_us", rise);
        row = {name, df, fdr_sim, o_on.avg_irl_db, pfdr_sim, ...
            o_on.peak_irl_db, o_off.peak_irl_db, o_3.peak_irl_db};
        rows(end + 1, :) = row; %#ok<SAGROW> few cases; size not known ahead
    end
end

results = cell2table(rows, VariableNames=["case", "df_mhz", "fdr_sim", "fdr_code", ...
    "pfdr_sim", "pfdr_rev2", "pfdr_rev2_no_bound", "pfdr_rev3"]);
results.err_fdr = results.fdr_code - results.fdr_sim;
results.err_rev2 = results.pfdr_rev2 - results.pfdr_sim;
results.err_rev2_no_bound = results.pfdr_rev2_no_bound - results.pfdr_sim;
results.err_rev3 = results.pfdr_rev3 - results.pfdr_sim;
shown = results(:, ["case", "df_mhz", "fdr_sim", "err_fdr", "pfdr_sim", ...
    "err_rev2", "err_rev2_no_bound", "err_rev3"]);
shown{:, 2:end} = round(shown{:, 2:end}, 1);
disp(shown)
