% step #1: multiply the modulated message with the carrier 
% step #2: pass the resulting signal through an LPF to remove the high
% frequency component

function [] = CoherentDetector(X,Fs,C,t,cutoff,msg,p,q,original_Fs)

    detected = 2 * (X.*C);
    detected_filtered_f = IdealLPF(detected,Fs,cutoff);
    detected = real(ifft(ifftshift(detected_filtered_f)));
    N = length(X);
    f_axis = (-floor(N/2):ceil(N/2)-1) * (Fs / N);
    
    
    figure("Name",msg);
    sgtitle(msg);
    subplot(1,2,1);
    plot(f_axis,20*log10(abs(detected_filtered_f) + 1e-10));
    xlim([-10e3 10e3]);
    ylim([-20 80]);
    title('Coherent detector — Frequency Domain');
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    grid on;
    
    subplot(1,2,2);
    plot(t,detected);
    title('Coherent detector — Time Domain');
    xlabel("Time (s)"); ylabel('Magnitude');
    grid on;
    
    
    rx = resample(detected, q, p);     % back to 48 kHz
    fname = msg + ".wav";
    % rx = rx/max(abs(rx)); %normalizing ruins the attenuation effect in
    % the audio file
    audiowrite(fname, rx, original_Fs);

end

