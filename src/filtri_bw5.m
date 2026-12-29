function [y, baza, nivo] = filtri_bw5(x, fs, talasic, nivo)
% FILTRI_BW5  Uklanjanje drifta diskretnom wavelet transformacijom.

if nargin < 3 || isempty(talasic), talasic = 'db8'; end
if nargin < 4 || isempty(nivo)
    nivo = round(log2(fs / (2*0.67)));
end

x = x(:);
[C, L] = wavedec(x, nivo, talasic);
baza   = wrcoef('a', C, L, talasic, nivo);
baza   = baza(:);
y      = x - baza;
end
