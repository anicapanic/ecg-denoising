function [y, b, a] = filtri_ma1(x, fs, fc, red)
% FILTRI_MA1  Butterworth niskopropusni filtar, unapred-unazad.

    if nargin < 3 || isempty(fc),  fc  = 40; end
    if nargin < 4 || isempty(red), red = 2;  end

    Wn = fc / (fs/2);
    [b, a] = butter(red, Wn, 'low');
    y = filtfilt(b, a, x);
end
