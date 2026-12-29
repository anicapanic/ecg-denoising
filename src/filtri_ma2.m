function [y, b] = filtri_ma2(x, fs, fc, N)
% FILTRI_MA2  FIR niskopropusni filtar sa linearnom fazom.

    if nargin < 3 || isempty(fc), fc = 40;   end
    if nargin < 4 || isempty(N),  N  = 1000; end
    if mod(N, 2) == 1, N = N + 1; end

    b = fir1(N, fc/(fs/2), 'low');

    x = x(:);
    D = N / 2;
    yp = fftfilt(b, [x; zeros(D, 1)]);
    y  = yp(D+1 : end);
end
