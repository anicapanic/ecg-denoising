function [y, w_skal] = dodaj_sum(x, w, snr_db)
% DODAJ_SUM  Dodaje sum signalu tako da SNR bude jednak zadatom.

x = x(:);  w = w(:);
N = numel(x);
if numel(w) < N
    error('Sum je kraci od signala.');
end
w = w(1:N);

xc = x - mean(x);
wc = w - mean(w);

Px = sum(xc.^2);
Pw = sum(wc.^2);

a = sqrt(Px / (Pw * 10^(snr_db/10)));
w_skal = a * wc;
y = x + w_skal;
end
