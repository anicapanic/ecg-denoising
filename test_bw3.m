% TEST_BW3  Metoda BW3 u poredjenju sa BW2.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
w = ucitaj_ekg('data/nstdb/bw', trajanje);
y = dodaj_sum(x_ref, w(:,1), 6);

fc = 0.67;
[y3, b3]      = filtri_bw3(y, fs, fc);
[y2, b2, a2]  = filtri_bw2(y, fs, fc);
[~,  b1, a1]  = filtri_bw1(y, fs, fc);

fprintf('BW3: %d koeficijenata (BW1/BW2: %d + %d)\n', numel(b3), numel(b2), numel(a2));
fprintf('Simetricnost koeficijenata: max|b - obrnuto b| = %.1e\n', max(abs(b3 - flip(b3))));

[H3, f] = freqz(b3, 1, 2^16, fs);
H2      = freqz(b2, a2, 2^16, fs);
[gd3, fg] = grpdelay(b3, 1, 2^16, fs);
gd1       = grpdelay(b1, a1, 2^16, fs);

figure
subplot(2,1,1)
plot(f, abs(H3), 'm', f, abs(H2).^2, 'b', 'LineWidth', 1.5)
xline(fc, 'k--'), yline(0.5, ':')
xlim([0 3]), grid on
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|')
title('Amplitudski odziv, fc = 0,67 Hz')
legend('BW3: FIR, red 3000', 'BW2: Butterworth red 2, filtfilt', 'Location', 'southeast')

subplot(2,1,2)
plot(fg, gd3/fs, 'm', fg, gd1/fs, 'r', 'LineWidth', 1.5)
xlim([0 20]), grid on
xlabel('Frekvencija (Hz)'), ylabel('Grupno kašnjenje (s)')
title('Grupno kašnjenje: FIR (pre nadoknade) i IIR u jednom prolazu')
legend('BW3: FIR', 'BW1: IIR, jedan prolaz')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
plot(t_ms, y2(os), 'b', t_ms, y3(os), 'm', 'LineWidth', 1.2)
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca, BW2 i BW3 (fc = 0,67 Hz)')
legend('referenca', 'BW2 (Butterworth, filtfilt)', 'BW3 (FIR)', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figure
plot(tm(prikaz), y(prikaz)  - x_ref(prikaz), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz), y2(prikaz) - x_ref(prikaz), 'b', 'LineWidth', 1.2)
plot(tm(prikaz), y3(prikaz) - x_ref(prikaz), 'm')
yline(0, 'k:'), hold off, grid on
xlabel('Vreme (s)'), ylabel('Greška (mV)')
title('Razlika u odnosu na referencu: pre filtriranja, BW2 i BW3 (fc = 0,67 Hz)')
legend('pre filtriranja (dodati drift)', 'BW2 (Butterworth, filtfilt)', 'BW3 (FIR)', 'Location', 'best')

sred = tm > 5 & tm < trajanje - 5;
fprintf('RMSE pre filtriranja:   %.3f mV\n', sqrt(mean((y(sred)  - x_ref(sred)).^2)));
fprintf('RMSE posle BW2 (0,67):  %.3f mV\n', sqrt(mean((y2(sred) - x_ref(sred)).^2)));
fprintf('RMSE posle BW3 (0,67):  %.3f mV\n', sqrt(mean((y3(sred) - x_ref(sred)).^2)));
