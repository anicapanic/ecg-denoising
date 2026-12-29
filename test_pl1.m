% TEST_PL1  Metoda PL1 za tri vrednosti Q.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
w = generisi_50hz(numel(x_ref), fs);
y = dodaj_sum(x_ref, w, 6);

Qs   = [10 30 50];
boje = {'r', 'b', [0 0.6 0]};
Y = zeros(numel(y), 3);  B = cell(1,3);  A = cell(1,3);
for i = 1:3
    [Y(:,i), B{i}, A{i}] = filtri_pl1(y, fs, Qs(i));
end
y50 = filtri_pl1(y, fs, 30, 1);

figure
subplot(2,1,1)
[H, f] = freqz(B{2}, A{2}, 2^16, fs);
plot(f, abs(H).^2, 'b', 'LineWidth', 1.2), grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|^2')
title('Ceo lanac notch filtara, Q = 30: useci na 50, 100 i 150 Hz')

subplot(2,1,2)
for i = 1:3
    [H, f] = freqz(B{i}, A{i}, 2^16, fs);
    plot(f, abs(H).^2, 'Color', boje{i}, 'LineWidth', 1.5), hold on
end
xregion(49.8, 50.2)
hold off, grid on
xlim([46 54]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|^2')
title('Usek oko 50 Hz za tri vrednosti Q (osenceno: 49,8-50,2 Hz)')
legend('Q = 10 (sirina 5 Hz)', 'Q = 30 (1,7 Hz)', 'Q = 50 (1 Hz)', 'Location', 'southeast')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
for i = 1:3
    plot(t_ms, Y(os,i), 'Color', boje{i}, 'LineWidth', 1.1)
end
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca i PL1 za tri vrednosti Q')
legend('referenca', 'Q = 10', 'Q = 30', 'Q = 50', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figure
ax = gobjects(1,3);
for i = 1:3
    ax(i) = subplot(3,1,i);
    plot(tm(prikaz), Y(prikaz,i) - x_ref(prikaz), 'Color', boje{i}), grid on
    ylabel('Greška (mV)'), title(sprintf('Greška posle PL1, Q = %d', Qs(i)))
end
linkaxes(ax, 'y')
xlabel('Vreme (s)')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
fprintf('RMSE pre filtriranja:            %.4f mV\n', rmse(y));
for i = 1:3
    fprintf('RMSE posle PL1, Q = %2d:          %.4f mV\n', Qs(i), rmse(Y(:,i)));
end
fprintf('RMSE posle PL1, Q = 30, samo 50: %.4f mV\n', rmse(y50));
