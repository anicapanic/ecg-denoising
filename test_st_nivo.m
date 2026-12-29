% TEST_ST_NIVO  Provera funkcije st_nivo.
addpath('src')

zapis = 100;  trajanje = 60;
ime = sprintf('data/mitdb/%d', zapis);
[sig, fs, tm, opis] = ucitaj_ekg(ime, trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, tip, jeOtk] = ucitaj_anotacije(ime);
uzmi = idx <= numel(x);
idx = idx(uzmi);  tip = tip(uzmi);  jeOtk = jeOtk(uzmi);
x_ref = ukloni_baznu_liniju(x, idx(jeOtk), fs);
w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
w_bez = filtri_bw3(w(:,1), fs);
w_bez = w_bez(round(5*fs) + (1:numel(x_ref))');
y = dodaj_sum(x_ref, w_bez, 6);

tol = 1e-9;
fprintf('--- Slucajevi sa poznatim odgovorom ---\n');

s = st_nivo(x_ref, x_ref, idx, tip, fs, zapis);
fprintf('1) yf = x:        n = %d, max|dST(J)| = %.2g uV, max|dR| = %.2g %%\n', ...
    s.n, max(abs(s.dST_J)), max(abs(s.dR_pct)));
assert(all(abs([s.dST_J; s.dST_J60; s.dR_uV]) < tol), 'Test 1 pao');

s = st_nivo(x_ref, x_ref + 0.1, idx, tip, fs, zapis);
fprintf('2) yf = x + 0,1:  max|dST(J)| = %.2g uV, max|dR| = %.2g %%\n', ...
    max(abs(s.dST_J)), max(abs(s.dR_pct)));
assert(all(abs([s.dST_J; s.dST_J60; s.dR_uV]) < 1e-6), 'Test 2 pao');

s = st_nivo(x_ref, 0.5 * x_ref, idx, tip, fs, zapis);
fprintf('3) yf = 0,5 x:    srednja promena R = %.4f %% (ocekivano -50)\n', s.dR_sr);
assert(all(abs(s.dR_pct + 50) < 1e-6), 'Test 3 pao');
fprintf('Slucajevi 1-3: prosli.\n\n');

Y   = {y, filtri_ma1(y, fs, 40), filtri_ma2(y, fs, 40), filtri_ma3(y, 4, 17), filtri_ma4(y)};
ime_m = {'bez filtriranja', 'MA1 Butterworth 40 Hz', 'MA2 FIR 40 Hz', ...
    'MA3 SG red 4, 17 odb.', 'MA4 wavelet sym5, 4 niv.'};

fprintf('Zapis %d, ma 6 dB, %d otkucaja klase N u oceni (5-%d s)\n', ...
    zapis, s.n, trajanje - 5);
fprintf('%-26s | %-28s | %-28s | %-24s\n', '', ...
    'ST u J: |dST| uV  >25  >100', 'ST u J+60: |dST| uV >25 >100', ...
    'R: sr. %   |%|  >IEC %');
for m = 1:numel(Y)
    s = st_nivo(x_ref, Y{m}, idx, tip, fs, zapis);
    fprintf('%-26s | %8.1f  %5.1f%% %5.1f%% | %8.1f  %5.1f%% %5.1f%% | %6.2f %6.2f %6.1f\n', ...
        ime_m{m}, s.absST_J, s.p25_J, s.p100_J, ...
        s.absST_J60, s.p25_J60, s.p100_J60, s.dR_sr, s.absR, s.pR);
end
fprintf('(>25 i >100: %% otkucaja sa |dST| preko 25 uV (IEC) i 100 uV (klinicki prag);\n');
fprintf(' >IEC: %% otkucaja kod kojih je promena R veca od IEC granice max(5%% R, 40 uV))\n');
