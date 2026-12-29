function [y, b, a] = filtri_bw2(x, fs, fc, red)
% FILTRI_BW2  Butterworth visokopropusni filtar, unapred-unazad.

    if nargin < 3 || isempty(fc),  fc  = 0.5; end
    if nargin < 4 || isempty(red), red = 2;   end

    Wn = fc / (fs/2);
    [b, a] = butter(red, Wn, 'high');
    y = filtfilt(b, a, x);
end
