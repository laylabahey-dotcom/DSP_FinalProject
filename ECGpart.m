%% ECG DENOISING - PART I FILTER DESIGN AND ANALYSIS
% Filters: FIR (window method), IIR Butterworth, IIR Chebyshev Type I
% Each method: high-pass (0.5 Hz), 50 Hz notch, low-pass (100 Hz)
clc;
clear;
close all;
rng(0);                         % reproducible EMG noise phases

Fs = 360;                       % Sampling frequency (Hz)
duration = 10;                  % Signal length (s)
t = 0:1/Fs:duration-1/Fs;       % Time vector

% SYNTHETIC ECG (sum of Gaussian P, Q, R, S, T waves)
HR = 75;                        % Heart rate (bpm)
T = 60/HR;                      % Duration of one beat (s)
ecg_phase = mod(t, T);          % Position within each beat

P  =  0.12 * exp(-((ecg_phase-0.16)/0.035).^2);
Q  = -0.15 * exp(-((ecg_phase-0.27)/0.012).^2);
R  =  1.00 * exp(-((ecg_phase-0.30)/0.012).^2);
S  = -0.25 * exp(-((ecg_phase-0.33)/0.015).^2);
Tw =  0.35 * exp(-((ecg_phase-0.52)/0.07).^2);

ECG = P + Q + R + S + Tw;

% ADD NOISE
% 1. Baseline wander (0.3 Hz, respiration)
baseline_noise = 0.3*sin(2*pi*0.3*t);

% 2. Power-line interference (50 Hz)
power_noise = 0.1*sin(2*pi*50*t);

% 3. EMG noise: sum of sinusoids 20-150 Hz with random phases
emg_noise = zeros(size(t));
for f_emg = 20:150
    random_phase = 2*pi*rand;
    emg_noise = emg_noise + sin(2*pi*f_emg*t + random_phase);
end
emg_noise = 0.08*emg_noise/sqrt(mean(emg_noise.^2));   % rms = 0.08

total_noise = baseline_noise + power_noise + emg_noise;
noisy_ECG   = ECG + total_noise;

% FIGURE 1: SIGNAL AND NOISE COMPONENTS (single figure)
figure('Name', 'Synthetic ECG and noise components', 'NumberTitle', 'off', ...
       'Position', [60 60 1200 700]);

subplot(3,2,1);
plot(t, ECG, 'b'); grid on;
title('Original Clean ECG'); xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,2,2);
plot(t, noisy_ECG); grid on;
title('Noisy ECG (all noise sources)'); xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,2,3);
plot(t, baseline_noise); grid on;
title('Baseline Wander (0.3 Hz)'); xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,2,4);
plot(t(1:73), power_noise(1:73)); grid on;       % first 0.2 s = 10 cycles
title('50 Hz Power-Line Interference (zoomed, 0.2 s)');
xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,2,5);
plot(t(1:Fs), emg_noise(1:Fs)); grid on;         % first 1 s
title('EMG Noise (20-150 Hz, first 1 s)'); xlabel('Time (s)'); ylabel('Amplitude');

subplot(3,2,6);
plot(t, total_noise); grid on;
title('Total Noise'); xlabel('Time (s)'); ylabel('Amplitude');

% COMMON FREQUENCY GRID (0 to Nyquist) AND DESIGN REGISTRY
num_points = 2049;
f = (0:num_points-1) * Fs/(2*(num_points-1));

D = struct('name', {}, 'b', {}, 'a', {});   % stores every design for the spec check

% 1A. FIR HIGH-PASS (fc = 0.5 Hz, Hamming, N = 2400)
fc = 0.5;                       % Cutoff frequency (Hz)
N = 2400;                       % Filter order (even -> type I linear phase)
fc_normalized = fc / Fs;
n = 0:N;
alpha = N/2;                    % Centre of symmetry (group delay in samples)

% Ideal low-pass impulse response (sinc)
h_lp = zeros(1, N+1);
for i = 1:N+1
    if n(i) == alpha
        h_lp(i) = 2 * fc_normalized;
    else
        h_lp(i) = sin(2*pi*fc_normalized*(n(i)-alpha)) / (pi*(n(i)-alpha));
    end
end

% Spectral inversion -> high-pass
h_hp = -h_lp;
h_hp(alpha+1) = 1 - h_lp(alpha+1);

% Hamming window (manual)
window = zeros(1, N+1);
for i = 1:N+1
    window(i) = 0.54 - 0.46*cos(2*pi*n(i)/N);
end
h_hp = h_hp .* window;

[mag, ph, stp, z, p] = analyze_fir(h_hp, f, Fs);
plot_filter_suite('FIR High-Pass (0.5 Hz, Hamming, N = 2400)', h_hp, stp, f, mag, ph, z, p, Fs, [0 5], true);
D(end+1) = struct('name', 'FIR High-Pass', 'b', h_hp, 'a', 1);

% 1B. FIR LOW-PASS (fc = 100 Hz, Hamming, N = 120)
fc_lp = 100;
N_lp = 120;
n_lp = 0:N_lp;
alpha_lp = N_lp / 2;
wc_lp = 2 * pi * fc_lp / Fs;

h_lp_ecg = zeros(1, N_lp + 1);
for i = 1:(N_lp + 1)
    m = n_lp(i) - alpha_lp;
    if m == 0
        h_lp_ecg(i) = wc_lp / pi;
    else
        h_lp_ecg(i) = sin(wc_lp * m) / (pi * m);
    end
    w_ham = 0.54 - 0.46 * cos(2 * pi * n_lp(i) / N_lp);
    h_lp_ecg(i) = h_lp_ecg(i) * w_ham;
end

[mag, ph, stp, z, p] = analyze_fir(h_lp_ecg, f, Fs);
plot_filter_suite('FIR Low-Pass (100 Hz, Hamming, N = 120)', h_lp_ecg, stp, f, mag, ph, z, p, Fs, [80 120], false);
D(end+1) = struct('name', 'FIR Low-Pass', 'b', h_lp_ecg, 'a', 1);

% 1C. FIR NOTCH / BANDSTOP (50 Hz, edges 48-52 Hz, Blackman, N = 600)
% N = 600 (not 300): Blackman main-lobe width ~ 5.5*Fs/N Hz. With N = 300 the
% lobe (~6.6 Hz) is wider than the 4 Hz notch and the depth at 50 Hz is only
% ~ -24 dB. N = 600 gives ~ -76 dB at 50 Hz.
f1_n = 48; f2_n = 52;
N_notch = 600;
n_nt = 0:N_notch;
alpha_nt = N_notch / 2;
w1 = 2 * pi * f1_n / Fs;
w2 = 2 * pi * f2_n / Fs;

% Ideal bandstop = all-pass - ideal band-pass
h_notch = zeros(1, N_notch + 1);
for i = 1:(N_notch + 1)
    m = n_nt(i) - alpha_nt;
    if m == 0
        h_notch(i) = 1 - (w2 - w1) / pi;
    else
        h_notch(i) = -(sin(w2 * m) - sin(w1 * m)) / (pi * m);
    end
    w_blk = 0.42 - 0.5*cos(2*pi*n_nt(i)/N_notch) + 0.08*cos(4*pi*n_nt(i)/N_notch);
    h_notch(i) = h_notch(i) * w_blk;
end

[mag, ph, stp, z, p] = analyze_fir(h_notch, f, Fs);
plot_filter_suite('FIR Notch (50 Hz, Blackman, N = 600)', h_notch, stp, f, mag, ph, z, p, Fs, [40 60], true);
D(end+1) = struct('name', 'FIR Notch', 'b', h_notch, 'a', 1);

% FIR coefficients go to a text file (2401 + 121 + 601 numbers)
fid = fopen('fir_coefficients.txt', 'w');
write_coeffs(fid, 'FIR High-Pass (N = 2400, Hamming, fc = 0.5 Hz)', h_hp);
write_coeffs(fid, 'FIR Low-Pass (N = 120, Hamming, fc = 100 Hz)', h_lp_ecg);
write_coeffs(fid, 'FIR Notch (N = 600, Blackman, 48-52 Hz)', h_notch);
fclose(fid);

% 2. IIR BUTTERWORTH (HP 0.5 Hz order 2, LP 100 Hz order 4, notch 48-52 Hz order 4)
[b_bw_hp, a_bw_hp] = design_butterworth_iir(2, 0.5, 'high', Fs);
show_iir('IIR Butterworth High-Pass (0.5 Hz, order 2)', 'Butterworth HP', b_bw_hp, a_bw_hp, f, Fs, 1440, [0 5]);
D(end+1) = struct('name', 'Butterworth HP', 'b', b_bw_hp, 'a', a_bw_hp);

[b_bw_lp, a_bw_lp] = design_butterworth_iir(4, 100, 'low', Fs);
show_iir('IIR Butterworth Low-Pass (100 Hz, order 4)', 'Butterworth LP', b_bw_lp, a_bw_lp, f, Fs, 200, [80 120]);
D(end+1) = struct('name', 'Butterworth LP', 'b', b_bw_lp, 'a', a_bw_lp);

[b_bw_nt, a_bw_nt] = design_butterworth_notch(2, 48, 52, Fs);
show_iir('IIR Butterworth Notch (50 Hz, order 4)', 'Butterworth Notch', b_bw_nt, a_bw_nt, f, Fs, 200, [40 60]);
D(end+1) = struct('name', 'Butterworth Notch', 'b', b_bw_nt, 'a', a_bw_nt);

% 3. IIR CHEBYSHEV TYPE I (Rp = 0.5 dB)
Rp = 0.5;                       % Passband ripple (dB)

[b_ch_hp, a_ch_hp] = design_cheby1_iir(2, Rp, 0.5, 'high', Fs);
show_iir('IIR Chebyshev-I High-Pass (0.5 Hz, order 2, Rp = 0.5 dB)', 'Chebyshev HP', b_ch_hp, a_ch_hp, f, Fs, 1440, [0 5]);
D(end+1) = struct('name', 'Chebyshev HP', 'b', b_ch_hp, 'a', a_ch_hp);

[b_ch_lp, a_ch_lp] = design_cheby1_iir(4, Rp, 100, 'low', Fs);
show_iir('IIR Chebyshev-I Low-Pass (100 Hz, order 4, Rp = 0.5 dB)', 'Chebyshev LP', b_ch_lp, a_ch_lp, f, Fs, 200, [80 120]);
D(end+1) = struct('name', 'Chebyshev LP', 'b', b_ch_lp, 'a', a_ch_lp);

[b_ch_nt, a_ch_nt] = design_cheby1_notch(2, Rp, 48, 52, Fs);
show_iir('IIR Chebyshev-I Notch (50 Hz, order 4, Rp = 0.5 dB)', 'Chebyshev Notch', b_ch_nt, a_ch_nt, f, Fs, 200, [40 60]);
D(end+1) = struct('name', 'Chebyshev Notch', 'b', b_ch_nt, 'a', a_ch_nt);

% 4. SPECIFICATION CHECK: gain (dB) at key frequencies, evaluated exactly
% Compare these numbers with the specifications you defined in the report.
probe = [0.1 0.3 0.5 1 5 40 48 50 52 60 100 105 150];
fprintf('\n%-18s %5s |', 'Filter', 'Order');
fprintf('%8g', probe);
fprintf('   (gain in dB at f in Hz)\n');
for k = 1:numel(D)
    g = 20*log10(max(abs(freq_resp(D(k).b, D(k).a, probe, Fs)), 1e-12));
    ord = max(length(D(k).b), length(D(k).a)) - 1;
    fprintf('%-18s %5d |', D(k).name, ord);
    fprintf('%8.1f', g);
    fprintf('\n');
end

% 5. IMPLEMENTATION AND VALIDATION

% Apply all three FIR filters in sequence:
% High-pass -> Notch -> Low-pass

fir_clean = run_cascade(ECG, ...
    h_hp, 1, h_notch, 1, h_lp_ecg, 1);

fir_noisy = run_cascade(noisy_ECG, ...
    h_hp, 1, h_notch, 1, h_lp_ecg, 1);


% Apply Butterworth filters in sequence

bw_clean = run_cascade(ECG, ...
    b_bw_hp, a_bw_hp, b_bw_nt, a_bw_nt, b_bw_lp, a_bw_lp);

bw_noisy = run_cascade(noisy_ECG, ...
    b_bw_hp, a_bw_hp, b_bw_nt, a_bw_nt, b_bw_lp, a_bw_lp);


% Apply Chebyshev filters in sequence

ch_clean = run_cascade(ECG, ...
    b_ch_hp, a_ch_hp, b_ch_nt, a_ch_nt, b_ch_lp, a_ch_lp);

ch_noisy = run_cascade(noisy_ECG, ...
    b_ch_hp, a_ch_hp, b_ch_nt, a_ch_nt, b_ch_lp, a_ch_lp);


% 5A. TIME-DOMAIN COMPARISON

% Ignore startup transients.
% FIR cascade order = 2400 + 600 + 120 = 3120.
% IIR filters are allowed a shorter settling period.

fir_start = 3121;
iir_start = 2*Fs + 1;

idx_fir = fir_start:length(t);
idx_bw = iir_start:length(t);
idx_ch = iir_start:length(t);

% Plot two seconds from each valid region.

plot_len = 2*Fs;

idx_plot_fir = idx_fir(1):idx_fir(1)+plot_len-1;
idx_plot_bw = idx_bw(1):idx_bw(1)+plot_len-1;
idx_plot_ch = idx_ch(1):idx_ch(1)+plot_len-1;

figure('Name','ECG Denoising - Time Domain Comparison', ...
       'NumberTitle','off','Position',[100 100 1200 750]);

subplot(3,1,1);
plot(t(idx_plot_fir), fir_clean(idx_plot_fir),'k--');
hold on;
plot(t(idx_plot_fir), fir_noisy(idx_plot_fir));
grid on;
title('FIR Denoised ECG');
xlabel('Time (s)');
ylabel('Amplitude');
legend('Filtered clean ECG','Filtered noisy ECG');

subplot(3,1,2);
plot(t(idx_plot_bw), bw_clean(idx_plot_bw),'k--');
hold on;
plot(t(idx_plot_bw), bw_noisy(idx_plot_bw));
grid on;
title('Butterworth Denoised ECG');
xlabel('Time (s)');
ylabel('Amplitude');
legend('Filtered clean ECG','Filtered noisy ECG');

subplot(3,1,3);
plot(t(idx_plot_ch), ch_clean(idx_plot_ch),'k--');
hold on;
plot(t(idx_plot_ch), ch_noisy(idx_plot_ch));
grid on;
title('Chebyshev Type I Denoised ECG');
xlabel('Time (s)');
ylabel('Amplitude');
legend('Filtered clean ECG','Filtered noisy ECG');


% 5B. SNR CALCULATION

% Input SNR is calculated before filtering.
% Output SNR compares filtered clean ECG with filtered noise.
% This separates noise suppression from the filter's own
% effect on the ECG waveform.

input_snr_fir = 10*log10( ...
    sum(ECG(idx_fir).^2) / sum(total_noise(idx_fir).^2));

output_snr_fir = 10*log10( ...
    sum(fir_clean(idx_fir).^2) / ...
    sum((fir_noisy(idx_fir)-fir_clean(idx_fir)).^2));

input_snr_bw = 10*log10( ...
    sum(ECG(idx_bw).^2) / sum(total_noise(idx_bw).^2));

output_snr_bw = 10*log10( ...
    sum(bw_clean(idx_bw).^2) / ...
    sum((bw_noisy(idx_bw)-bw_clean(idx_bw)).^2));

input_snr_ch = 10*log10( ...
    sum(ECG(idx_ch).^2) / sum(total_noise(idx_ch).^2));

output_snr_ch = 10*log10( ...
    sum(ch_clean(idx_ch).^2) / ...
    sum((ch_noisy(idx_ch)-ch_clean(idx_ch)).^2));

snr_improvement_fir = output_snr_fir-input_snr_fir;
snr_improvement_bw = output_snr_bw-input_snr_bw;
snr_improvement_ch = output_snr_ch-input_snr_ch;

fprintf('\n========== SNR COMPARISON ==========\n');
fprintf('FIR input SNR:       %.2f dB\n',input_snr_fir);
fprintf('FIR output SNR:      %.2f dB\n',output_snr_fir);
fprintf('FIR improvement:     %.2f dB\n',snr_improvement_fir);

fprintf('\nButterworth input SNR:   %.2f dB\n',input_snr_bw);
fprintf('Butterworth output SNR:  %.2f dB\n',output_snr_bw);
fprintf('Butterworth improvement: %.2f dB\n',snr_improvement_bw);

fprintf('\nChebyshev input SNR:     %.2f dB\n',input_snr_ch);
fprintf('Chebyshev output SNR:    %.2f dB\n',output_snr_ch);
fprintf('Chebyshev improvement:   %.2f dB\n',snr_improvement_ch);


% 5C. WELCH POWER SPECTRAL DENSITY (PSD)

% Use 2-second segments, 50 percent overlap, and 1024 FFT points.

segment_length = 2*Fs;
overlap_length = Fs;
nfft = 1024;

[f_psd, psd_noisy] = welch_manual( ...
    noisy_ECG,Fs,segment_length,overlap_length,nfft);

[~, psd_fir] = welch_manual( ...
    fir_noisy(idx_fir),Fs,segment_length,overlap_length,nfft);

[~, psd_bw] = welch_manual( ...
    bw_noisy(idx_bw),Fs,segment_length,overlap_length,nfft);

[~, psd_ch] = welch_manual( ...
    ch_noisy(idx_ch),Fs,segment_length,overlap_length,nfft);

figure('Name','Welch PSD Comparison', ...
       'NumberTitle','off','Position',[100 100 1100 650]);

plot(f_psd,10*log10(max(psd_noisy,1e-12)));
hold on;
plot(f_psd,10*log10(max(psd_fir,1e-12)));
plot(f_psd,10*log10(max(psd_bw,1e-12)));
plot(f_psd,10*log10(max(psd_ch,1e-12)));

grid on;
xlim([0 180]);
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
title('Welch Power Spectral Density Comparison');
legend('Original noisy ECG','FIR','Butterworth','Chebyshev');


% 5D. STFT SPECTROGRAM COMPARISON

% Use the same segment length and hop for all signals.

stft_window = 256;
stft_hop = 64;
stft_nfft = 512;

[f_stft,t_stft,S_noisy] = stft_manual( ...
    noisy_ECG,Fs,stft_window,stft_hop,stft_nfft);

[~,t_fir,S_fir] = stft_manual( ...
    fir_noisy(idx_fir),Fs,stft_window,stft_hop,stft_nfft);

[~,t_bw,S_bw] = stft_manual( ...
    bw_noisy(idx_bw),Fs,stft_window,stft_hop,stft_nfft);

[~,t_ch,S_ch] = stft_manual( ...
    ch_noisy(idx_ch),Fs,stft_window,stft_hop,stft_nfft);

figure('Name','STFT Spectrogram Comparison', ...
       'NumberTitle','off','Position',[100 100 1200 850]);

subplot(4,1,1);
imagesc(t_stft,f_stft,10*log10(max(S_noisy,1e-12)));
axis xy;
ylim([0 150]);
colorbar;
title('Original Noisy ECG');
ylabel('Frequency (Hz)');

subplot(4,1,2);
imagesc(t_fir,f_stft,10*log10(max(S_fir,1e-12)));
axis xy;
ylim([0 150]);
colorbar;
title('FIR Filtered ECG');
ylabel('Frequency (Hz)');

subplot(4,1,3);
imagesc(t_bw,f_stft,10*log10(max(S_bw,1e-12)));
axis xy;
ylim([0 150]);
colorbar;
title('Butterworth Filtered ECG');
ylabel('Frequency (Hz)');

subplot(4,1,4);
imagesc(t_ch,f_stft,10*log10(max(S_ch,1e-12)));
axis xy;
ylim([0 150]);
colorbar;
title('Chebyshev Filtered ECG');
xlabel('Time (s)');
ylabel('Frequency (Hz)');


% 5E. SNR IMPROVEMENT SUMMARY

fprintf('\n========== FINAL COMPARISON ==========\n');
fprintf('%-18s %12s %12s %15s\n', ...
    'Filter','Input SNR','Output SNR','Improvement');

fprintf('%-18s %10.2f %12.2f %12.2f dB\n', ...
    'FIR',input_snr_fir,output_snr_fir,snr_improvement_fir);

fprintf('%-18s %10.2f %12.2f %12.2f dB\n', ...
    'Butterworth',input_snr_bw,output_snr_bw,snr_improvement_bw);

fprintf('%-18s %10.2f %12.2f %12.2f dB\n', ...
    'Chebyshev',input_snr_ch,output_snr_ch,snr_improvement_ch);

fprintf('\nImplementation and validation completed.\n');

%%  HELPER FUNCTIONS

function H = freq_resp(b, a, f, Fs)
    % H(e^jw) = B(e^jw)/A(e^jw), evaluated manually at the frequencies in f (Hz)
    b = b(:).';  a = a(:).';
    w = 2 * pi * f / Fs;
    nb = 0:(length(b)-1);
    na = 0:(length(a)-1);
    H = zeros(size(f));
    for k = 1:length(f)
        H(k) = sum(b .* exp(-1j*w(k)*nb)) / sum(a .* exp(-1j*w(k)*na));
    end
end

function [mag_dB, ph_deg, step_resp, z_roots, p_roots] = analyze_fir(h, f, Fs)
    H = freq_resp(h, 1, f, Fs);
    mag_dB = 20 * log10(max(abs(H), 1e-12));
    ph_deg = angle(H) * 180 / pi;
    step_resp = cumsum(h);
    z_roots = roots(h);
    p_roots = zeros(length(h)-1, 1);      % FIR: all poles at z = 0
end

function [mag_dB, ph_deg, imp, step_resp, z_roots, p_roots] = analyze_iir(b, a, f, Fs, M_len)
    H = freq_resp(b, a, f, Fs);
    mag_dB = 20 * log10(max(abs(H), 1e-12));
    ph_deg = angle(H) * 180 / pi;
    imp       = diff_eq_sim(b, a, [1, zeros(1, M_len - 1)]);
    step_resp = diff_eq_sim(b, a, ones(1, M_len));
    z_roots = roots(b);
    p_roots = roots(a);
end

function show_iir(title_str, short_name, b, a, f, Fs, M_len, zoom_band)
    % Print coefficients, then draw the single analysis figure for one IIR filter
    fprintf('\n%s\n', short_name);
    fprintf('  b = '); fprintf('%.12g  ', b); fprintf('\n');
    fprintf('  a = '); fprintf('%.12g  ', a); fprintf('\n');
    [mag, ph, imp, stp, z, p] = analyze_iir(b, a, f, Fs, M_len);
    plot_filter_suite(title_str, imp, stp, f, mag, ph, z, p, Fs, zoom_band, false);
end

function plot_filter_suite(name_str, imp, step_resp, f, mag_dB, ph_deg, z_roots, p_roots, Fs, zoom_band, hide_center)
    % One figure, six panels: magnitude, zoomed magnitude, phase,
    % impulse response, step response, pole-zero diagram.
    n_idx = 0:(length(imp)-1);
    figure('Name', name_str, 'NumberTitle', 'off', 'Position', [60 60 1300 650]);

    subplot(2,3,1);
    plot(f, mag_dB); grid on;
    title('Magnitude Response'); xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    xlim([0 Fs/2]); ylim([-100 5]);

    subplot(2,3,2);
    idx = (f >= zoom_band(1)) & (f <= zoom_band(2));
    plot(f(idx), mag_dB(idx)); grid on;
    title(sprintf('Magnitude Zoom (%g - %g Hz)', zoom_band(1), zoom_band(2)));
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    xlim(zoom_band); ylim([-100 5]);

    subplot(2,3,3);
    plot(f, unwrap_phase_deg(ph_deg)); grid on;
    title('Phase Response (unwrapped)'); xlabel('Frequency (Hz)'); ylabel('Phase (degrees)');
    xlim([0 Fs/2]);

    subplot(2,3,4);
    imp_plot = imp;
    ttl = 'Impulse Response';
    if hide_center
        % The centre tap of the FIR high-pass/notch is ~1 and hides all the other taps
        c = (length(imp) + 1) / 2;
        ttl = {'Impulse Response', sprintf('(h[%d] = %.4f omitted)', c-1, imp(c))};
        imp_plot(c) = NaN;
    end
    if length(imp) > 150
        plot(n_idx, imp_plot);                      % too many samples for stems to stay separate
    else
        stem(n_idx, imp_plot, 'Marker', 'none');
    end
    grid on;
    title(ttl); xlabel('Sample'); ylabel('Amplitude');

    subplot(2,3,5);
    plot(n_idx, step_resp); grid on;
    title('Step Response'); xlabel('Sample'); ylabel('Amplitude');

    subplot(2,3,6);
    th = linspace(0, 2*pi, 400);
    plot(cos(th), sin(th), 'k--'); hold on;
    plot(real(z_roots), imag(z_roots), 'bo', 'MarkerSize', 4);
    plot(real(p_roots), imag(p_roots), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
    axis equal; grid on;
    if all(p_roots == 0)
        pole_lbl = sprintf('Poles (%d at z = 0)', length(p_roots));
    else
        pole_lbl = 'Poles';
    end
    title('Pole-Zero Diagram'); xlabel('Real'); ylabel('Imaginary');
    legend('Unit Circle', 'Zeros', pole_lbl, 'Location', 'best');

    if exist('sgtitle', 'file') == 2
        sgtitle(name_str);
    end
end

function ph_unwrapped = unwrap_phase_deg(ph_deg)
    % Unwrap phase (degrees) manually
    ph_unwrapped = ph_deg;
    for k = 2:length(ph_unwrapped)
        diff_ang = ph_unwrapped(k) - ph_unwrapped(k-1);
        while diff_ang > 180
            ph_unwrapped(k:end) = ph_unwrapped(k:end) - 360;
            diff_ang = ph_unwrapped(k) - ph_unwrapped(k-1);
        end
        while diff_ang < -180
            ph_unwrapped(k:end) = ph_unwrapped(k:end) + 360;
            diff_ang = ph_unwrapped(k) - ph_unwrapped(k-1);
        end
    end
end

function write_coeffs(fid, label, h)
    fprintf(fid, '%s\n', label);
    fprintf(fid, '%.12e\n', h);
    fprintf(fid, '\n');
end

function [b, a] = design_butterworth_iir(order, fc, ftype, Fs)
    Wc = tan(pi * fc / Fs);                 % pre-warped cutoff (bilinear with c = 1)
    k = 1:order;
    s_poles = exp(1j * (pi/2 + pi*(2*k - 1)/(2*order)));

    if strcmpi(ftype, 'low')
        p_a = Wc * s_poles;
        z_a = [];
        k_gain = Wc^order;
    elseif strcmpi(ftype, 'high')
        p_a = Wc ./ s_poles;
        z_a = zeros(order, 1);
        k_gain = 1;
    else
        error('Use ''low'' or ''high'' for design_butterworth_iir.');
    end

    [b, a] = bilinear_from_zp(z_a, p_a, k_gain);
end

function [b, a] = design_butterworth_notch(base_order, f1, f2, Fs)
    W1 = tan(pi * f1 / Fs);
    W2 = tan(pi * f2 / Fs);
    Bw = W2 - W1;
    W02 = W1 * W2;

    k = 1:base_order;
    s_lp = exp(1j * (pi/2 + pi*(2*k - 1)/(2*base_order)));

    % Bandstop transformation s_lp = Bw*s/(s^2 + W02)
    % pole p_k  ->  roots of p_k*s^2 - Bw*s + p_k*W02 = 0
    p_a = [];
    for idx = 1:base_order
        pk = s_lp(idx);
        rts = roots([pk, -Bw, pk * W02]);
        p_a = [p_a; rts]; %#ok<AGROW>
    end
    w0 = sqrt(W02);
    z_a = repmat([1j*w0; -1j*w0], base_order, 1);

    % DC gain = 1
    num_s0 = prod(-z_a);
    den_s0 = prod(-p_a);
    k_gain = real(den_s0 / num_s0);

    [b, a] = bilinear_from_zp(z_a, p_a, k_gain);
end

function [b, a] = design_cheby1_iir(order, Rp, fc, ftype, Fs)
    Wc = tan(pi * fc / Fs);
    eps_val = sqrt(10^(Rp/10) - 1);
    mu = asinh(1 / eps_val) / order;
    k = 1:order;
    theta = pi * (2*k - 1) / (2*order);
    s_poles = -sinh(mu) * sin(theta) + 1j * cosh(mu) * cos(theta);

    if strcmpi(ftype, 'low')
        p_a = Wc * s_poles;
        z_a = [];
        if mod(order, 2) == 0
            dc_gain = 1 / sqrt(1 + eps_val^2);
        else
            dc_gain = 1;
        end
        k_gain = dc_gain * prod(-p_a);
    elseif strcmpi(ftype, 'high')
        p_a = Wc ./ s_poles;
        z_a = zeros(order, 1);
        if mod(order, 2) == 0
            k_gain = 1 / sqrt(1 + eps_val^2);
        else
            k_gain = 1;
        end
    else
        error('Use ''low'' or ''high'' for design_cheby1_iir.');
    end

    [b, a] = bilinear_from_zp(z_a, p_a, k_gain);
end

function [b, a] = design_cheby1_notch(base_order, Rp, f1, f2, Fs)
    W1 = tan(pi * f1 / Fs);
    W2 = tan(pi * f2 / Fs);
    Bw = W2 - W1;
    W02 = W1 * W2;

    eps_val = sqrt(10^(Rp/10) - 1);
    mu = asinh(1 / eps_val) / base_order;
    k = 1:base_order;
    theta = pi * (2*k - 1) / (2*base_order);
    s_lp = -sinh(mu) * sin(theta) + 1j * cosh(mu) * cos(theta);

    p_a = [];
    for idx = 1:base_order
        pk = s_lp(idx);
        rts = roots([pk, -Bw, pk * W02]);
        p_a = [p_a; rts]; %#ok<AGROW>
    end
    w0 = sqrt(W02);
    z_a = repmat([1j*w0; -1j*w0], base_order, 1);

    if mod(base_order, 2) == 0
        dc_target = 1 / sqrt(1 + eps_val^2);
    else
        dc_target = 1;
    end
    num_s0 = prod(-z_a);
    den_s0 = prod(-p_a);
    k_gain = real(dc_target * (den_s0 / num_s0));

    [b, a] = bilinear_from_zp(z_a, p_a, k_gain);
end

function [b, a] = bilinear_from_zp(z_a, p_a, k_gain)
    % Bilinear transform s = (1 - z^-1)/(1 + z^-1), i.e. c = 1.
    % c MUST be 1 because the design functions pre-warp with Wc = tan(pi*fc/Fs).
    % (c = 2*Fs would need Wc = 2*Fs*tan(pi*fc/Fs) instead.)
    c = 1;
    num_poly = 1;
    den_poly = 1;

    % Pole p_i -> (1 - p_i/c) - (1 + p_i/c) z^-1
    for i = 1:length(p_a)
        pi_val = p_a(i);
        den_poly = poly_mult(den_poly, [(1 - pi_val/c), -(1 + pi_val/c)]);
    end

    % Zero z_i -> (1 - z_i/c) - (1 + z_i/c) z^-1
    for i = 1:length(z_a)
        zi_val = z_a(i);
        num_poly = poly_mult(num_poly, [(1 - zi_val/c), -(1 + zi_val/c)]);
    end

    % Extra (1 + z^-1) factors for the relative degree (zeros at s = infinity)
    rel_deg = length(den_poly) - length(num_poly);
    for r = 1:rel_deg
        num_poly = poly_mult(num_poly, [1, 1]);
    end

    % Fix the overall gain by matching analog and digital responses at one frequency
    w_test = 0.2;
    s_test = 1j * c * tan(w_test / 2);
    z_test = exp(1j * w_test);

    H_a = k_gain * prod(s_test - z_a) / prod(s_test - p_a);
    H_d_unscaled = poly_eval(num_poly, z_test^-1) / poly_eval(den_poly, z_test^-1);
    scale = H_a / H_d_unscaled;

    b = real(scale * num_poly);
    a = real(den_poly);
    b = b / a(1);
    a = a / a(1);
end

function c_out = poly_mult(u, v)
    % Manual polynomial multiplication (convolution in z^-1)
    nu = length(u);
    nv = length(v);
    c_out = zeros(1, nu + nv - 1);
    for i = 1:nu
        for j = 1:nv
            c_out(i + j - 1) = c_out(i + j - 1) + u(i) * v(j);
        end
    end
end

function val = poly_eval(coeffs, x)
    % Horner's method: coeffs(1) + coeffs(2)*x + ...
    val = 0;
    for k = length(coeffs):-1:1
        val = val * x + coeffs(k);
    end
end

function y = diff_eq_sim(b, a, x)
    % Direct difference-equation simulation
    N_x = length(x);
    nb = length(b);
    na = length(a);
    y = zeros(1, N_x);
    for n = 1:N_x
        acc = 0;
        for i = 0:(nb-1)
            if (n - i) >= 1
                acc = acc + b(i+1) * x(n - i);
            end
        end
        for j = 1:(na-1)
            if (n - j) >= 1
                acc = acc - a(j+1) * y(n - j);
            end
        end
        y(n) = acc / a(1);
    end
end


