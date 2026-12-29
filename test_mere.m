% TEST_MERE  Provera funkcije mere.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, tip, jeOtk] = ucitaj_anotacije('data/mitdb/100');
uzmi = jeOtk & idx <= numel(x);
x_ref = ukloni_baznu_liniju(x, idx(uzmi), fs);
w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
w_bez = filtri_bw3(w(:,1), fs);
w_bez = w_bez(round(5*fs) + (1:numel(x_ref))');
y = dodaj_sum(x_ref, w_bez, 6);

tol = 1e-10;
fprintf('--- Slucajevi sa poznatim odgovorom ---\n');

m = mere(x_ref, y, x_ref, fs);
fprintf('1) yf = x:        RMSE = %.2g, PRD = %.2g %%, r = %.6f, SNR_imp = %g dB\n', ...
    m.RMSE, m.PRD, m.r, m.SNR_imp);
assert(m.RMSE < tol && m.PRD < tol && abs(m.r - 1) < tol && isinf(m.SNR_imp), 'Test 1 pao');

m = mere(x_ref, y, y, fs);
fprintf('2) yf = y:        RMSE = %.4f mV, SNR_ul = %.3f dB, SNR_izl = %.3f dB, SNR_imp = %.2g dB\n', ...
    m.RMSE, m.SNR_ul, m.SNR_izl, m.SNR_imp);
assert(abs(m.SNR_imp) < tol, 'Test 2 pao');

m = mere(x_ref, y, y, fs, 0);
fprintf('2b) ceo signal:   SNR_ul = %.6f dB (ocekivano 6)\n', m.SNR_ul);
assert(abs(m.SNR_ul - 6) < 1e-9, 'Test 2b pao');

xs = mean(x_ref(tm > 5 & tm < trajanje - 5));
m = mere(x_ref, y, xs + 0.5*(x_ref - xs), fs);
fprintf('3) yf = 0,5 x:    r = %.6f, PRD = %.1f %% (ocekivano 50 %%)\n', m.r, m.PRD);
assert(abs(m.r - 1) < tol && abs(m.PRD - 50) < 1e-8, 'Test 3 pao');

m = mere(x_ref, y, x_ref + 0.1, fs);
fprintf('4) yf = x + 0,1:  r = %.6f, RMSE = %.2g mV (ocekivano 0)\n', m.r, m.RMSE);
assert(abs(m.r - 1) < tol && m.RMSE < tol, 'Test 4 pao');
fprintf('Slucajevi 1-4: prosli.\n\n');

Y = {filtri_ma1(y, fs, 40), filtri_ma2(y, fs, 40), filtri_ma3(y, 4, 17), filtri_ma4(y)};
ime = {'MA1 Butterworth 40 Hz', 'MA2 FIR 40 Hz', 'MA3 SG red 4, 17 odb.', 'MA4 wavelet sym5, 4 niv.'};
m0 = mere(x_ref, y, y, fs);
fprintf('%-26s %9s %8s %9s %8s\n', 'metoda', 'RMSE(mV)', 'PRD(%)', 'SNRimp', 'r');
fprintf('%-26s %9.4f %8.1f %9.2f %8.4f\n', 'bez filtriranja', m0.RMSE, m0.PRD, m0.SNR_imp, m0.r);
for i = 1:4
    m = mere(x_ref, y, Y{i}, fs);
    fprintf('%-26s %9.4f %8.1f %9.2f %8.4f\n', ime{i}, m.RMSE, m.PRD, m.SNR_imp, m.r);
    assert(abs(m.SNR_imp - 20*log10(m0.RMSE / m.RMSE)) < 1e-9, 'Veza SNR_imp i RMSE ne vazi');
end
