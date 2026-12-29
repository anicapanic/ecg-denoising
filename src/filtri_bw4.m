function [y, baza, med1] = filtri_bw4(x, fs, prozor1_s, prozor2_s)
% FILTRI_BW4  Dvostruki medijan filtar.

    if nargin < 3 || isempty(prozor1_s), prozor1_s = 0.2; end
    if nargin < 4 || isempty(prozor2_s), prozor2_s = 0.6; end

    x  = x(:);
    n1 = 2*floor(prozor1_s*fs/2) + 1;
    n2 = 2*floor(prozor2_s*fs/2) + 1;

    med1 = medfilt1(x,    n1, 'truncate');
    baza = medfilt1(med1, n2, 'truncate');

    y = x - baza;
end
