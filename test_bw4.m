% TEST_BW4  Metoda BW4 u poredjenju sa BW2.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
w = ucitaj_ekg('data/nstdb/bw', trajanje);
[y, w_skal] = dodaj_sum(x_ref, w(:,1), 6);

[y4, baza4, med1] = filtri_bw4(y, fs);
y2 = filtri_bw2(y, fs);

prikaz = tm >= 20 & tm <= 24;
figure
subplot(2,1,1)
plot(tm(prikaz), y(prikaz), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz), med1(prikaz), 'g', 'LineWidth', 1.5)
plot(tm(prikaz), baza4(prikaz), 'r', 'LineWidth', 2)
hold off, grid on
ylabel('Amplituda (mV)')
title('Zasumljen signal, posle 1. medijana (200 ms) i posle 2. medijana (600 ms)')
legend('zasumljen signal', 'posle 1. medijana', 'procena bazne linije', 'Location', 'best')

subplot(2,1,2)
prikaz2 = tm >= 5 & tm <= 55;
plot(tm(prikaz2), w_skal(prikaz2), 'k', 'LineWidth', 1.5), hold on
plot(tm(prikaz2), baza4(prikaz2), 'r')
hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Stvarno dodat drift i procena bazne linije (BW4)')
legend('dodati drift', 'procena BW4', 'Location', 'best')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
plot(t_ms, y2(os), 'b', t_ms, y4(os), 'g', 'LineWidth', 1.2)
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca, BW2 i BW4')
legend('referenca', 'BW2 (Butterworth, filtfilt)', 'BW4 (dvostruki medijan)', 'Location', 'best')

figure
plot(tm(prikaz2), y(prikaz2)  - x_ref(prikaz2), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz2), y2(prikaz2) - x_ref(prikaz2), 'b', 'LineWidth', 1.2)
plot(tm(prikaz2), y4(prikaz2) - x_ref(prikaz2), 'g')
yline(0, 'k:'), hold off, grid on
xlabel('Vreme (s)'), ylabel('Greška (mV)')
title('Razlika u odnosu na referencu: pre filtriranja, BW2 i BW4')
legend('pre filtriranja (dodati drift)', 'BW2 (Butterworth, filtfilt)', 'BW4 (dvostruki medijan)', 'Location', 'best')

sred = tm > 5 & tm < trajanje - 5;
fprintf('RMSE pre filtriranja: %.3f mV\n', sqrt(mean((y(sred)  - x_ref(sred)).^2)));
fprintf('RMSE posle BW2:       %.3f mV\n', sqrt(mean((y2(sred) - x_ref(sred)).^2)));
fprintf('RMSE posle BW4:       %.3f mV\n', sqrt(mean((y4(sred) - x_ref(sred)).^2)));
