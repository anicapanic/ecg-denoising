% TEST_PL2  Metoda PL2 u poredjenju sa PL1.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
w = generisi_50hz(numel(x_ref), fs);
y = dodaj_sum(x_ref, w, 6);

[y2, b2]      = filtri_pl2(y, fs);
[y1, b1, a1]  = filtri_pl1(y, fs, 10);
y1_30         = filtri_pl1(y, fs, 30);

fprintf('PL2: %d koeficijenata; PL1: %d + %d\n', numel(b2), numel(b1), numel(a1));

[H2, f] = freqz(b2, 1, 2^16, fs);
H1      = freqz(b1, a1, 2^16, fs);
figure
subplot(2,1,1)
plot(f, abs(H2), 'm', f, abs(H1).^2, 'b', 'LineWidth', 1.2), grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Ceo opseg: PL2 (FIR) i PL1 (notch, Q = 10)')
legend('PL2: FIR, |H|', 'PL1: notch, |H|^2', 'Location', 'southwest')

subplot(2,1,2)
plot(f, abs(H2), 'm', f, abs(H1).^2, 'b', 'LineWidth', 1.5), hold on
xregion(49.8, 50.2)
hold off, grid on
xlim([44 56]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Oko 50 Hz (osenčeno: 49,8-50,2 Hz)')
legend('PL2: FIR 48-52 Hz', 'PL1: notch, Q = 10', 'Location', 'southeast')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
plot(t_ms, y1(os), 'b', 'LineWidth', 1.1)
plot(t_ms, y2(os), 'm', 'LineWidth', 1.1)
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca, PL1 (Q = 10) i PL2')
legend('referenca', 'PL1 (notch, Q = 10)', 'PL2 (FIR)', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figure
ax(1) = subplot(2,1,1);
plot(tm(prikaz), y1(prikaz) - x_ref(prikaz), 'b'), grid on
ylabel('Greška (mV)'), title('Greška posle PL1 (notch, Q = 10)')
ax(2) = subplot(2,1,2);
plot(tm(prikaz), y2(prikaz) - x_ref(prikaz), 'm'), grid on
ylabel('Greška (mV)'), title('Greška posle PL2 (FIR 48-52 Hz)')
linkaxes(ax, 'y')
xlabel('Vreme (s)')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
fprintf('RMSE pre filtriranja:     %.4f mV\n', rmse(y));
fprintf('RMSE posle PL1 (Q = 10):  %.4f mV\n', rmse(y1));
fprintf('RMSE posle PL1 (Q = 30):  %.4f mV   (za poredjenje)\n', rmse(y1_30));
fprintf('RMSE posle PL2 (FIR):     %.4f mV\n', rmse(y2));
