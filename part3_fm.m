%% Experiment 3: Frequency Modulation (NBFM & WBFM)
clear; clc; close all;

%% Step 1 & 2: Read Audio Signal and Plot Spectrum
[m, Fs] = audioread('eric.wav');
% Convert to mono if stereo
if size(m, 2) > 1
    m = mean(m, 2);
end

N = length(m);
t = (0:N-1)' / Fs;

% Compute centered FFT
M = fftshift(fft(m));
f = (-floor(N/2):ceil(N/2)-1)' * (Fs / N);

figure('Name', 'Original Audio Signal');
subplot(2, 1, 1);
plot(t, m);
title('Original Audio Signal — Time Domain');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2, 1, 2);
plot(f / 1e3, abs(M) / N);
title('Original Audio Signal — Frequency Domain');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
grid on;

%% Step 3: Ideal Low-Pass Filter (BW = 4 kHz)
fm = 4000;
M_filtered = M;
M_filtered(abs(f) > fm) = 0;

% Reconstruct filtered signal in time domain
m_filtered = real(ifft(ifftshift(M_filtered)));

figure('Name', 'Filtered Audio Signal (BW = 4 kHz)');
subplot(2, 1, 1);
plot(t, m_filtered);
title('Filtered Audio Signal — Time Domain (BW = 4 kHz)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2, 1, 2);
plot(f / 1e3, abs(M_filtered) / N);
title('Filtered Audio Signal — Frequency Domain (BW = 4 kHz)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-10 10]);
grid on;

audiowrite('exp3_filtered.wav', m_filtered, Fs);
% sound(m_filtered, Fs);

%% Step 4: NBFM & WBFM Signal Generation
Ac = 1;
Fc = 100e3;
Fs_new = 5 * Fc;

[p, q] = rat(Fs_new / Fs, 1e-6);
m_resampled = resample(m_filtered, p, q);

% Trim to an exact multiple of 5 samples (1 carrier cycle) to avoid FFT leakage
m_resampled = m_resampled(1 : end - mod(length(m_resampled), 5));

N_mod = length(m_resampled);
t_new = (0:N_mod-1)' / Fs_new;   % Column vector to match integral_m
f_mod = (-floor(N_mod/2):ceil(N_mod/2)-1)' * (Fs_new / N_mod);

% Modulation indices (beta << 1 for NBFM, beta >> 1 for WBFM)
beta_N = 0.2;
beta_W = 5;

% Peak frequency deviations (Hz)
delta_f_N = beta_N * fm;   % 800 Hz
delta_f_W = beta_W * fm;   % 20 kHz

% Frequency sensitivities (Hz / unit amplitude)
kf_N = delta_f_N / max(abs(m_resampled));
kf_W = delta_f_W / max(abs(m_resampled));

% Numerical integration of the message signal
integral_m = cumsum(m_resampled) / Fs_new;

% Generate FM signals
NBFM = Ac * cos(2*pi*Fc*t_new + 2*pi*kf_N*integral_m);
WBFM = Ac * cos(2*pi*Fc*t_new + 2*pi*kf_W*integral_m);

% Compute spectra
NBFM_F = fftshift(fft(NBFM));
WBFM_F = fftshift(fft(WBFM));

figure('Name', 'NBFM vs WBFM Spectra');
subplot(2, 1, 1);
plot(f_mod / 1e3, abs(NBFM_F) / N_mod);
title('NBFM Spectrum (\beta = 0.2, \Delta f = 800 Hz)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([60 140]);
grid on;

subplot(2, 1, 2);
plot(f_mod / 1e3, abs(WBFM_F) / N_mod);
title('WBFM Spectrum (\beta = 5, \Delta f = 20 kHz)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([60 140]);
grid on;

%% Step 5: FM Demodulation (Differentiator + Envelope Detector)
d_NBFM = diff(NBFM) * Fs_new;
d_WBFM = diff(WBFM) * Fs_new;

% Envelope detection via Hilbert transform
env_N = abs(hilbert(d_NBFM));
env_W = abs(hilbert(d_WBFM));

% Trim 10 ms from both ends (silent regions) to remove Hilbert edge transients
edge = round(0.01 * Fs_new);
env_N = env_N(edge+1 : end-edge);
env_W = env_W(edge+1 : end-edge);
t_demod = t_new(edge+1 : end-1-edge);

% Remove DC offset and normalize
received_N = env_N - mean(env_N);
received_N = received_N / max(abs(received_N));

received_W = env_W - mean(env_W);
received_W = received_W / max(abs(received_W));

figure('Name', 'Demodulated FM Signals');
subplot(2, 1, 1);
plot(t_demod, received_N);
title('Demodulated NBFM Signal — Time Domain');
xlabel('Time (s)');
ylabel('Normalized Amplitude');
grid on;

subplot(2, 1, 2);
plot(t_demod, received_W);
title('Demodulated WBFM Signal — Time Domain');
xlabel('Time (s)');
ylabel('Normalized Amplitude');
grid on;

%% Step 6: Save Demodulated Audio & Zoomed Waveform Comparison
received_N_audio = resample(received_N, q, p);
received_W_audio = resample(received_W, q, p);

% Guard against minor resampling overshoot before writing WAV
received_N_audio = received_N_audio / max(abs(received_N_audio));
received_W_audio = received_W_audio / max(abs(received_W_audio));

audiowrite('exp3_nbfm_demod.wav', received_N_audio, Fs);
audiowrite('exp3_wbfm_demod.wav', received_W_audio, Fs);
% sound(received_N_audio, Fs);
% pause(length(received_N_audio)/Fs + 1);
% sound(received_W_audio, Fs);

% Compare original and recovered waveforms on an active speech slice (1.00–1.02 s)
original = m_resampled(edge+1 : end-1-edge);
original = original / max(abs(original));

idx = (t_demod >= 1.00) & (t_demod <= 1.02);

figure('Name', 'Original vs Recovered FM Comparison');
subplot(3, 1, 1);
plot(t_demod(idx), original(idx));
title('Original Message Signal (1.00–1.02 s)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(3, 1, 2);
plot(t_demod(idx), received_N(idx));
title('Recovered NBFM Message (1.00–1.02 s)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(3, 1, 3);
plot(t_demod(idx), received_W(idx));
title('Recovered WBFM Message (1.00–1.02 s)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

%% Step 7: Demodulation Error (MSE)
MSE_NBFM = mean((original - received_N).^2);
MSE_WBFM = mean((original - received_W).^2);

fprintf('NBFM MSE = %.6f\n', MSE_NBFM);
fprintf('WBFM MSE = %.6f\n', MSE_WBFM);