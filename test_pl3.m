% TEST_PL3  Metoda PL3 za tri koraka ucenja.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
w = generisi_50hz(numel(x_ref), fs);
[y, w_skal] = dodaj_sum(x_ref, w, 6);

a = (w - mean(w)) \ w_skal;
amp_prava = a * (1 + 0.1*sin(2*pi*0.1*tm));

Qs   = [10 30 50];
boje = {'r', 'b', [0 0.6 0]};
Y3 = zeros(numel(y), 3);  Y1 = zeros(numel(y), 3);  AMP = cell(1,3);
for i = 1:3
    [Y3(:,i), AMP{i}, mu] = filtri_pl3(y, fs, Qs(i));
    Y1(:,i) = filtri_pl1(y, fs, Qs(i));
    fprintf('Q = %2d: mu = %.4f (50 Hz), %.4f (100 Hz), %.4f (150 Hz); ispravka pojacanja x %.3f\n', ...
        Qs(i), mu(1), mu(3), mu(5), 1 - sum(mu(1:2:end)));
end

figure
subplot(2,1,1)
prvih = tm <= 0.5;
plot(tm(prvih), w_skal(prvih), 'k', 'LineWidth', 1.5), hold on
plot(tm(prvih), y(prvih) - Y3(prvih,2), 'b')
hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Prvih 0,5 s: stvarna smetnja i procena LMS-a (Q = 30)')
legend('stvarna smetnja', 'procena LMS-a', 'Location', 'best')

subplot(2,1,2)
plot(tm, amp_prava, 'k', 'LineWidth', 2), hold on
for i = 1:3
    plot(tm, AMP{i}(:,1), 'Color', boje{i})
end
hold off, grid on
xlim([0 60])
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Amplituda smetnje na 50 Hz: stvarna i naucena')
legend('stvarna', 'LMS, Q = 10', 'LMS, Q = 30', 'LMS, Q = 50', 'Location', 'best')

k  = find(R/fs > 25, 1);
os = R(k) - round(0.3*fs) : R(k) + round(0.6*fs);
t_ms = (os - R(k)) / fs * 1000;
figure
plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
for i = 1:3
    plot(t_ms, Y3(os,i), 'Color', boje{i}, 'LineWidth', 1.1)
end
xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
hold off, grid on
xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
title('Isti otkucaj: referenca i PL3 (LMS) za tri vrednosti Q')
legend('referenca', 'Q = 10', 'Q = 30', 'Q = 50', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figure
ax = gobjects(1,3);
for i = 1:3
    ax(i) = subplot(3,1,i);
    plot(tm(prikaz), Y3(prikaz,i) - x_ref(prikaz), 'Color', boje{i}), grid on
    ylabel('Greška (mV)'), title(sprintf('Greška posle PL3 (LMS), Q = %d', Qs(i)))
end
linkaxes(ax, 'y')
xlabel('Vreme (s)')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
fprintf('\nRMSE pre filtriranja: %.4f mV\n', rmse(y));
for i = 1:3
    fprintf('Q = %2d:  PL3 (LMS) %.4f mV   PL1 (notch) %.4f mV\n', Qs(i), rmse(Y3(:,i)), rmse(Y1(:,i)));
end
