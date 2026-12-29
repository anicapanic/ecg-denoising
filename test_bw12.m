% TEST_BW12  Metode BW1 i BW2 na zapisu 100.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);

w = ucitaj_ekg('data/nstdb/bw', trajanje);
w = w(:,1);
y = dodaj_sum(x_ref, w, 6);

[y1, b, a] = filtri_bw1(y, fs);
y2         = filtri_bw2(y, fs);

[H, f] = freqz(b, a, 2^16, fs);
figure
subplot(2,1,1)
plot(f, abs(H), 'r', f, abs(H).^2, 'b', 'LineWidth', 1.5)
xline(0.5, 'k--'), yline(1/sqrt(2), ':'), yline(0.5, ':')
xlim([0 3]), grid on
ylabel('|H(f)|'), title('Amplitudski odziv (fc = 0,5 Hz, red 2)')
legend('BW1: jedan prolaz |H|', 'BW2: filtfilt |H|^2', 'Location', 'southeast')
subplot(2,1,2)
plot(f, angle(H)*180/pi, 'r', f, zeros(size(f)), 'b', 'LineWidth', 1.5)
xlim([0 3]), grid on
xlabel('Frekvencija (Hz)'), ylabel('Faza (stepeni)')
title('Fazni odziv')
legend('BW1', 'BW2 (nulta faza)')

prikaz = tm >= 5 & tm <= 55;
signali = {x_ref, y, y1, y2};
naslovi = {'Referenca (bez drifta)', 'Sa dodatim driftom, SNR = 6 dB', ...
    'BW1: jedan prolaz', 'BW2: filtfilt'};
figure
for k = 1:4
    subplot(4,1,k)
    plot(tm(prikaz), signali{k}(prikaz)), grid on
    ylim([-1 1.5]), title(naslovi{k})
end
xlabel('Vreme (s)')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
plot(t_ms, y1(os), 'r', t_ms, y2(os), 'b', 'LineWidth', 1.2)
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca, BW1 i BW2')
legend('referenca', 'BW1 (jedan prolaz)', 'BW2 (filtfilt)', 'Location', 'best')

figure
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz), y1(prikaz) - x_ref(prikaz), 'r')
plot(tm(prikaz), y2(prikaz) - x_ref(prikaz), 'b', 'LineWidth', 1.2)
yline(0, 'k:'), hold off, grid on
xlabel('Vreme (s)'), ylabel('Greška (mV)')
title('Razlika u odnosu na referencu: pre filtriranja, BW1 i BW2')
legend('pre filtriranja (dodati drift)', 'BW1 (jedan prolaz)', 'BW2 (filtfilt)', 'Location', 'best')

sred = tm > 5 & tm < trajanje - 5;
fprintf('RMSE pre filtriranja: %.3f mV\n', sqrt(mean((y(sred)  - x_ref(sred)).^2)));
fprintf('RMSE posle BW1:       %.3f mV\n', sqrt(mean((y1(sred) - x_ref(sred)).^2)));
fprintf('RMSE posle BW2:       %.3f mV\n', sqrt(mean((y2(sred) - x_ref(sred)).^2)));
