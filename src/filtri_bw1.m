function [y, b, a] = filtri_bw1(x, fs, fc, red)
% FILTRI_BW1  Butterworth visokopropusni filtar, jedan prolaz.

    if nargin < 3 || isempty(fc),  fc  = 0.5; end
    if nargin < 4 || isempty(red), red = 2;   end

    Wn = fc / (fs/2);
    [b, a] = butter(red, Wn, 'high');
    y = filter(b, a, x);
end
