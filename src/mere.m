function m = mere(x, y, yf, fs, ivica)
% MERE  RMSE, PRD, SNR_imp i koeficijent korelacije.

if nargin < 5 || isempty(ivica), ivica = 5; end

x = x(:);  y = y(:);  yf = yf(:);
N = numel(x);
t = (0:N-1)' / fs;
if ivica > 0
    sel = t > ivica & t < N/fs - ivica;
else
    sel = true(N, 1);
end
x = x(sel);  y = y(sel);  yf = yf(sel);

xc    = x - mean(x);
e_ul  = (y  - mean(y))  - xc;
e_izl = (yf - mean(yf)) - xc;
Px    = sum(xc.^2);

m.RMSE    = sqrt(mean(e_izl.^2));
m.PRD     = 100 * sqrt(sum(e_izl.^2) / Px);
m.SNR_ul  = 10 * log10(Px / sum(e_ul.^2));
m.SNR_izl = 10 * log10(Px / sum(e_izl.^2));
m.SNR_imp = m.SNR_izl - m.SNR_ul;
R = corrcoef(x, yf);
m.r = R(1, 2);
end
