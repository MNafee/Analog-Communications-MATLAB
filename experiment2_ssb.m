%% Experiment Two: Single Sideband (SSB) Modulation
clear; clc; close all;

audio_filename = 'eric.wav';

%% Step 1: Read audio file and plot spectrum
[m_raw, Fs] = audioread(audio_filename);

if size(m_raw, 2) > 1
    m_raw = mean(m_raw, 2);
end

N = length(m_raw);
f = (-floor(N/2) : ceil(N/2) - 1) * (Fs / N);
M_raw_f = fftshift(fft(m_raw));

figure('Name', 'Step 1: Original Audio Spectrum');
plot(f / 1e3, abs(M_raw_f) / N);
title('Spectrum of Original Audio Signal');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
grid on;

%% Step 2 & 3: Ideal LPF (BW = 4 kHz)
BW = 4000;
H_lpf_baseband = abs(f) <= BW;
M_filt_f = M_raw_f .* H_lpf_baseband(:);
m_filtered = real(ifft(ifftshift(M_filt_f)));
t_base = (0 : N - 1)' / Fs;

figure('Name', 'Step 3: Filtered Baseband Signal (BW = 4 kHz)');
subplot(2, 1, 1);
plot(t_base, m_filtered);
title('Filtered Audio Signal (Time Domain, BW = 4 kHz)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2, 1, 2);
plot(f / 1e3, abs(M_filt_f) / N);
title('Filtered Audio Signal Spectrum (BW = 4 kHz)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-10 10]);
grid on;

audiowrite('step3_filtered.wav', m_filtered, Fs);

%% Step 4: DSB-SC Modulation (Fc = 100 kHz, Fs = 5*Fc)
Fc = 100e3;
Fs_mod = 5 * Fc;

m_up = resample(m_filtered, Fs_mod, Fs);
m_up = m_up(1 : end - mod(length(m_up), 5));

N_mod = length(m_up);
t_mod = (0 : N_mod - 1)' / Fs_mod;
f_mod = (-floor(N_mod/2) : ceil(N_mod/2) - 1) * (Fs_mod / N_mod);

carrier = cos(2 * pi * Fc * t_mod);
s_dsb_sc = m_up .* carrier;
S_dsb_sc_f = fftshift(fft(s_dsb_sc));

figure('Name', 'Step 4: DSB-SC Spectrum');
plot(f_mod / 1e3, abs(S_dsb_sc_f) / N_mod);
title('DSB-SC Modulated Signal Spectrum (Fc = 100 kHz)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-130 130]);
grid on;

%% Step 5: SSB-SC (LSB Only) using Ideal Filter
H_ideal_lsb = abs(f_mod) <= (Fc + 1e-6);
S_ssb_ideal_f = S_dsb_sc_f .* H_ideal_lsb(:);
s_ssb_ideal = real(ifft(ifftshift(S_ssb_ideal_f)));

figure('Name', 'Step 5: SSB-SC (LSB) Spectrum - Ideal Filter');
plot(f_mod / 1e3, abs(S_ssb_ideal_f) / N_mod);
title('SSB-SC Modulated Signal Spectrum (LSB Only, Ideal Filter)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-130 130]);
grid on;

%% Step 6: Coherent Detection of SSB-SC (No Noise, Ideal Filter)
demod_raw_ideal = s_ssb_ideal .* (4 * carrier);
Demod_raw_ideal_f = fftshift(fft(demod_raw_ideal));

H_ideal_demod = abs(f_mod) <= BW;
R_ssb_ideal_f = Demod_raw_ideal_f .* H_ideal_demod(:);
r_ssb_ideal_up = real(ifft(ifftshift(R_ssb_ideal_f)));

r_ssb_ideal = resample(r_ssb_ideal_up, Fs, Fs_mod);
t_rx = (0 : length(r_ssb_ideal) - 1)' / Fs;
f_rx = (-floor(length(r_ssb_ideal)/2) : ceil(length(r_ssb_ideal)/2) - 1) * (Fs / length(r_ssb_ideal));
R_ssb_ideal_rx_f = fftshift(fft(r_ssb_ideal));

figure('Name', 'Step 6: Demodulated SSB-SC (Ideal Filter, No Noise)');
subplot(2, 1, 1);
plot(t_rx, r_ssb_ideal);
title('Demodulated SSB-SC Waveform (Ideal Filter, No Noise)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2, 1, 2);
plot(f_rx / 1e3, abs(R_ssb_ideal_rx_f) / length(r_ssb_ideal));
title('Demodulated SSB-SC Spectrum (Ideal Filter, No Noise)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-10 10]);
grid on;

audiowrite('step6_ssb_ideal.wav', r_ssb_ideal, Fs);

%% Step 7: SSB-SC & Coherent Detection using 4th-Order Butterworth Filter
[b_ssb, a_ssb] = butter(4, Fc / (Fs_mod / 2), 'low');
s_ssb_butter = filter(b_ssb, a_ssb, s_dsb_sc);
S_ssb_butter_f = fftshift(fft(s_ssb_butter));

figure('Name', 'Step 7a: SSB-SC Spectrum - 4th Order Butterworth');
plot(f_mod / 1e3, abs(S_ssb_butter_f) / N_mod);
title('SSB-SC Modulated Signal Spectrum (4th-Order Butterworth Filter)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-130 130]);
grid on;

demod_raw_butter = s_ssb_butter .* (4 * carrier);
[b_lpf, a_lpf] = butter(4, BW / (Fs_mod / 2), 'low');
r_ssb_butter_up = filter(b_lpf, a_lpf, demod_raw_butter);

r_ssb_butter = resample(r_ssb_butter_up, Fs, Fs_mod);
R_ssb_butter_rx_f = fftshift(fft(r_ssb_butter));

figure('Name', 'Step 7b: Demodulated SSB-SC (4th-Order Butterworth)');
subplot(2, 1, 1);
plot(t_rx, r_ssb_butter);
title('Demodulated SSB-SC Waveform (4th-Order Butterworth Filter)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2, 1, 2);
plot(f_rx / 1e3, abs(R_ssb_butter_rx_f) / length(r_ssb_butter));
title('Demodulated SSB-SC Spectrum (4th-Order Butterworth Filter)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-10 10]);
grid on;

audiowrite('step7_ssb_butterworth.wav', r_ssb_butter, Fs);

%% Step 8: Coherent Detection with AWGN (SNR = 0, 10, 30 dB)
snr_list = [0, 10, 30];

for k = 1:length(snr_list)
    snr_db = snr_list(k);
    
    s_ssb_noisy = awgn(s_ssb_ideal, snr_db, 'measured');
    
    demod_noisy = s_ssb_noisy .* (4 * carrier);
    Demod_noisy_f = fftshift(fft(demod_noisy));
    R_noisy_f = Demod_noisy_f .* H_ideal_demod(:);
    r_noisy_up = real(ifft(ifftshift(R_noisy_f)));
    
    r_noisy = resample(r_noisy_up, Fs, Fs_mod);
    R_noisy_rx_f = fftshift(fft(r_noisy));
    
    figure('Name', sprintf('Step 8: Demodulated SSB-SC with SNR = %d dB', snr_db));
    subplot(2, 1, 1);
    plot(t_rx, r_noisy);
    title(sprintf('Demodulated SSB-SC Waveform (SNR = %d dB)', snr_db));
    xlabel('Time (s)');
    ylabel('Amplitude');
    grid on;
    
    subplot(2, 1, 2);
    plot(f_rx / 1e3, abs(R_noisy_rx_f) / length(r_noisy));
    title(sprintf('Demodulated SSB-SC Spectrum (SNR = %d dB)', snr_db));
    xlabel('Frequency (kHz)');
    ylabel('Magnitude');
    xlim([-10 10]);
    grid on;
    
    audiowrite(sprintf('step8_ssb_snr%d.wav', snr_db), r_noisy, Fs);
end

%% Step 9: SSB-TC Modulation & Envelope Detection (No Noise)
dc_bias = 2 * max(abs(m_up));
s_dsb_tc = (m_up + dc_bias) .* carrier;
S_dsb_tc_f = fftshift(fft(s_dsb_tc));

S_ssb_tc_f = S_dsb_tc_f .* H_ideal_lsb(:);
s_ssb_tc = real(ifft(ifftshift(S_ssb_tc_f)));

figure('Name', 'Step 9a: SSB-TC Modulated Signal');
subplot(2, 1, 1);
plot(t_mod, s_ssb_tc);
title('SSB-TC Modulated Signal (Time Domain)');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

subplot(2, 1, 2);
plot(f_mod / 1e3, abs(S_ssb_tc_f) / N_mod);
title('SSB-TC Modulated Signal Spectrum (LSB + Carrier)');
xlabel('Frequency (kHz)');
ylabel('Magnitude');
xlim([-130 130]);
grid on;

env_ssb_tc = abs(hilbert(s_ssb_tc));
r_ssb_tc_up = env_ssb_tc - mean(env_ssb_tc);
r_ssb_tc = resample(r_ssb_tc_up, Fs, Fs_mod);

figure('Name', 'Step 9b: Envelope Detector Output for SSB-TC');
plot(t_rx, r_ssb_tc);
title('Demodulated SSB-TC Waveform using Envelope Detector');
xlabel('Time (s)');
ylabel('Amplitude');
grid on;

audiowrite('step9_ssb_tc_envelope.wav', r_ssb_tc, Fs);
