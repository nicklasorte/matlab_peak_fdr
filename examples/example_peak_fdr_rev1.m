%EXAMPLE_PEAK_FDR_REV1 Average and peak FDR for a made-up pulsed radar pair.
%   Synthetic curves; no real system data. Run it from anywhere:
%       run("<repo>/examples/example_peak_fdr_rev1.m")

addpath(fullfile(fileparts(mfilename("fullpath")), ".."));
setup_peak_fdr_rev1();

% Two-sided emission curve of the interferer (offset MHz, attenuation dB).
tx_f = [-20 -2 -1.2 -1 0 1 1.2 2 20];
tx_a = [ 60 20    3  0 0 0   3 20 60];
% Two-sided selectivity curve of the victim receiver.
rx_f = [-8 -0.8 -0.5 -0.4 0 0.4 0.5 0.8 8];
rx_a = [70   20    3    0 0   0   3  20 70];

df = (-30:30)';    % interferer tuned frequency minus receiver tuned frequency (MHz)

% Unmodulated pulse: 10 us pulse width, 1000 pulses per second.
o = fdr_ifire_rev2(tx_f, tx_a, rx_f, rx_a, df, ...
    waveform="radar", pulse_width_us=10, prf_pps=1000);
fprintf("On-tune rejection: average %.2f dB, peak %.2f dB\n", o.otr_db, o.peak_irl_db(df == 0));

% Linear FM chirp: 50 us pulse, 2 MHz chirp shift.
c = fdr_ifire_rev2(tx_f, tx_a, rx_f, rx_a, df, ...
    waveform="chirp", pulse_width_us=50, prf_pps=1000, chirp_shift_mhz=2);

plot(df, o.avg_irl_db, df, o.peak_irl_db, df, c.peak_irl_db);
grid on
xlabel("Frequency separation (MHz)");
ylabel("FDR (dB)");
legend("Average", "Peak, unmodulated pulse", "Peak, chirp", Location="north");
