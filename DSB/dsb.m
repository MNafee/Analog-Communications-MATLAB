close all;
[original, original_Fs] = audioread("eric.wav");
original = original(:,1);
N = length(original);

%% Time plot
t = linspace(0, (N-1) / original_Fs, N); 

figure();
plot(t,original)
title("Original Signal — Time Domain")
xlabel("Time (s)"); ylabel('Magnitude');
grid on;

%% Frequency plot
%N_fft = 2^nextpow2(N);
N_fft = N;
f_axis = (-N_fft/2:N_fft/2-1) * (original_Fs / N_fft);  % frequency axis in Hz

X_fft = fftshift(fft(original));

% Convert to dB (add small epsilon to avoid log(0))
X_db = 20*log10(abs(X_fft) + 1e-10);

figure();

plot(f_axis, X_db);
title('Original Signal — Frequency Domain');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
grid on;



%% Ideal lpf with cutoff at 4khz


X_filtered_freq = IdealLPF(original,original_Fs,4000);
X_filtered_freq_db = 20*log10(abs(X_filtered_freq) + 1e-10);

figure();
plot(f_axis,X_filtered_freq_db);
title('Filtered Signal — Frequency domain');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
grid on;



X_filtered = real(ifft(ifftshift(X_filtered_freq)));
%X_filtered = X_filtered(1:N);
audiowrite("output.wav",X_filtered,original_Fs);

%% Modulation


f_carrier = 100000;
f_resampled = 5*f_carrier;

[p,q] = rat(f_resampled/original_Fs,1e-6);
X_filtered_resampled = resample(X_filtered,p,q);
N_resampled = length(X_filtered_resampled);
N_fft_resampled = 2^nextpow2(N_resampled);
t_resampled = linspace(0,(N_resampled-1)/f_resampled,N_resampled);
f_axis_resampled = (-N_fft_resampled/2:N_fft_resampled/2-1) * (f_resampled / N_fft_resampled);  % frequency axis in Hz



%M_fft = fftshift(fft(X_filtered_resampled, N_fft_resampled));
%M_db = 20*log10(abs(M_fft) + 1e-10);

%figure();
%plot(f_axis_resampled, M_db);
%grid on;
%title('Resampled Message Spectrum');
%xlabel('Frequency (Hz)');
%ylabel('Magnitude (dB)');




carrier = cos(2 * pi * f_carrier * t_resampled);



DBS_SC = X_filtered_resampled .* carrier';

DBS_TC = (2*max(abs(X_filtered_resampled)) + X_filtered_resampled) .* carrier';


DBS_SC_f = fftshift(fft(DBS_SC,N_fft_resampled));
DBS_SC_f_db = 20*log10(abs(DBS_SC_f) + 1e-10);

DBS_TC_f = fftshift(fft(DBS_TC,N_fft_resampled));
DBS_TC_f_db = 20*log10(abs(DBS_TC_f) + 1e-10);

figure();
plot(f_axis_resampled,DBS_SC_f_db);
xlim([-150e3 150e3])
title('DSB-SC — Frequency Domain')
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
grid on;

figure();
plot(f_axis_resampled,DBS_TC_f_db);
xlim([-150e3 150e3])
title('DSB-TC — Frequency Domain')
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
grid on;


% THE DSB_SC and DSB-TC don't look right, like the resampled message has
% values outside the lpf bw of 4k, this is because the resample function uses a
% non-ideal filter in it.
% wana mkasel ashof how to create a perfect resample.



%%  Envelope Detection

envelope_SC = abs(hilbert(DBS_SC));
envelope_TC = abs(hilbert(DBS_TC));

resampled_SC = resample(envelope_SC,q,p);
resampled_TC = resample(envelope_TC,q,p);
resampled_TC = resampled_TC - mean(resampled_TC);

resampled_SC = resampled_SC / max(abs(resampled_SC)); % normalization
resampled_TC = resampled_TC / max(abs(resampled_TC));

audiowrite("output_SC.wav",resampled_SC,original_Fs);
audiowrite("output_TC.wav",resampled_TC,original_Fs);

t_rx = (0:length(resampled_TC)-1)'/original_Fs;

figure; plot(t_rx,resampled_SC);
title("Envelop Detector DSB-SC — Time Domain" );
xlabel("Time (s)"); ylabel('Magnitude');
grid on;

figure; plot(t_rx,resampled_TC);
title("Envelop Detector DSB-TC — Time Domain" );
xlabel("Time (s)"); ylabel('Magnitude');
grid on;



% Note: as seen in the time domain figure for the DSB_SC, the envelop gives
% |m(t)|, due to phase reversals when the msg signals crosses the x-axis,
% consequently, the received message is distorted.
% That's why the envelope detector is more suitable for the conventional AM
% DSB_TC modulated signal.

%%  Synchronous/Cohrent Detector

t_cohDet = (0:length(DBS_SC)-1)'/f_resampled;
c1 = cos(2 * pi * f_carrier * t_cohDet);
c2 = cos(2 * pi * (f_carrier + 100) * t_cohDet);
c3 = cos(2 * pi * f_carrier * t_cohDet + (20*pi/180));
X_snr0  = awgn(DBS_SC,0 ,"measured");
X_snr10 = awgn(DBS_SC,10,"measured");
X_snr30 = awgn(DBS_SC,30,"measured");

CoherentDetector(X_snr0,f_resampled,c1,t_cohDet,4000,"Coherent Detector SNR_0",p,q,original_Fs);
CoherentDetector(X_snr10,f_resampled,c1,t_cohDet,4000,"Coherent Detector SNR_10",p,q,original_Fs);
CoherentDetector(X_snr30,f_resampled,c1,t_cohDet,4000,"Coherent Detector SNR_30",p,q,original_Fs);
CoherentDetector(DBS_SC,f_resampled,c2,t_cohDet,4000,"Coherent Detector with Frequency Shift",p,q,original_Fs);
CoherentDetector(DBS_SC,f_resampled,c3,t_cohDet,4000,"Coherent Detector with Phase Shift",p,q,original_Fs);