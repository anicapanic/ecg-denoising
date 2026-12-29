% TEST_BW5  Metoda BW5 u poredjenju sa BW3.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
w = ucitaj_ekg('data/nstdb/bw', trajanje);
[y, w_skal] = dodaj_sum(x_ref, w(:,1), 6);

[y5, baza5, nivo] = filtri_bw5(y, fs);
y3 = filtri_bw3(y, fs);

fprintf('BW5: db8, nivo %d; aproksimacija pokriva 0 do %.2f Hz\n', nivo, fs/2^(nivo+1));

prikaz = tm >= 5 & tm <= 55;
figure
plot(tm(prikaz), w_skal(prikaz), 'k', 'LineWidth', 1.5), hold on
plot(tm(prikaz), baza5(prikaz), 'r')
hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Stvarno dodat drift i procena bazne linije (BW5, aproksimacija nivoa 8)')
legend('dodati drift', 'procena BW5', 'Location', 'best')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
plot(t_ms, y3(os), 'm', 'LineWidth', 1.2)
plot(t_ms, y5(os), 'Color', [0 0.6 0.6], 'LineWidth', 1.2)
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca, BW3 i BW5')
legend('referenca', 'BW3 (FIR)', 'BW5 (wavelet)', 'Location', 'best')

figure
plot(tm(prikaz), y(prikaz)  - x_ref(prikaz), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz), y3(prikaz) - x_ref(prikaz), 'm')
plot(tm(prikaz), y5(prikaz) - x_ref(prikaz), 'Color', [0 0.6 0.6], 'LineWidth', 1.2)
yline(0, 'k:'), hold off, grid on
xlabel('Vreme (s)'), ylabel('Greška (mV)')
title('Razlika u odnosu na referencu: pre filtriranja, BW3 i BW5')
legend('pre filtriranja (dodati drift)', 'BW3 (FIR)', 'BW5 (wavelet)', 'Location', 'best')

sred = tm > 5 & tm < trajanje - 5;
fprintf('RMSE pre filtriranja: %.3f mV\n', sqrt(mean((y(sred)  - x_ref(sred)).^2)));
fprintf('RMSE posle BW3:       %.3f mV\n', sqrt(mean((y3(sred) - x_ref(sred)).^2)));
fprintf('RMSE posle BW5:       %.3f mV\n', sqrt(mean((y5(sred) - x_ref(sred)).^2)));
