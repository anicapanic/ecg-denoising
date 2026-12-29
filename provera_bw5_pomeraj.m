% PROVERA_BW5_POMERAJ  Pomeraj procene drifta metode BW5 u odnosu na dodati drift.
addpath('src')

z = 100;  trajanje = 300;  snr = 6;

ime = sprintf('data/mitdb/%d', z);
[sig, fs, tm, opis] = ucitaj_ekg(ime, trajanje);
x = sig(:, strcmp(opis, 'MLII'));
N = numel(x);
[idx, tip, jeOtk] = ucitaj_anotacije(ime);
u = idx <= N;  idx = idx(u);  tip = tip(u);
Tz = st_tacke();  Tz = Tz(Tz(:,1) == z, :);
kN = ismember(tip, Tz(:,2));
[~, red] = ismember(tip(kN), Tz(:,2));
x_ref = ukloni_baznu_liniju(x, idx(kN), fs, Tz(red, 3) - 20);

w_bw = ucitaj_ekg('data/nstdb/bw', trajanje);  w_bw = w_bw(1:N, 1);
[y_bw, wsk_bw] = dodaj_sum(x_ref, w_bw, snr);
x_ref = x_ref(:);  wsk_bw = wsk_bw(:);

[~, baza5, nivo] = filtri_bw5(y_bw, fs);

[C, L] = wavedec(x_ref, nivo, 'db8');   a_ref = wrcoef('a', C, L, 'db8', nivo);  a_ref = a_ref(:);
[C, L] = wavedec(wsk_bw, nivo, 'db8');  a_w   = wrcoef('a', C, L, 'db8', nivo);  a_w   = a_w(:);

sred = tm(:) > 5 & tm(:) < trajanje - 5;
pomeraj = baza5 - wsk_bw;
ostatak = a_w - wsk_bw;

fprintf('BW5: db8, nivo %d, aproksimacija 0 do %.2f Hz; zapis %d, %d s, SNR %d dB\n', ...
    nivo, fs/2^(nivo+1), z, trajanje, snr);
fprintf('(a) srednja vrednost cistog EKG-a, mean(x_ref):          %.4f mV\n', mean(x_ref(sred)));
fprintf('(b) prosecan pomeraj na slici, mean(baza5 - drift):      %.4f mV\n', mean(pomeraj(sred)));
fprintf('(c) aproksimacija cistog EKG-a: min %.4f, max %.4f mV\n', min(a_ref(sred)), max(a_ref(sred)));
fprintf('    pomeraj na slici:            min %.4f, max %.4f mV\n', min(pomeraj(sred)), max(pomeraj(sred)));
fprintf('(d) RMS dela drifta iznad 0,70 Hz:                       %.4f mV\n', sqrt(mean(ostatak(sred).^2)));
fprintf('(e) provera linearnosti, max|baza5 - (a_ref + a_w)|:     %.1e mV\n', ...
    max(abs(baza5(sred) - (a_ref(sred) + a_w(sred)))));
