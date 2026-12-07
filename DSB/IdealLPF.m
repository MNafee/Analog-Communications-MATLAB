function [X_filtered_freq] = IdealLPF(X,Fs,cutoff)

    N = length(X);
    f_axis = (-floor(N/2):ceil(N/2)-1) * (Fs / N);

    X_fft = fftshift(fft(X));

    H = abs(f_axis) <= cutoff; % vector with 1 where -cutoff < f_axis < cutoff, 0 otherwise
    X_filtered_freq = X_fft.*H';

end

