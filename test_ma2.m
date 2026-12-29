% TEST_MA2  Metoda MA2 u poredjenju sa MA1.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, tip, jeOtk] = ucitaj_anotacije('data/mitdb/100');
uzmi = jeOtk & idx <= numel(x);
R    = idx(uzmi);
tipR = tip(uzmi);
x_ref = ukloni_baznu_liniju(x, R, fs);

w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
w = w(:,1);
w_bez = filtri_bw3(w, fs);
iv = round(5*fs) + (1:numel(x_ref))';
w_bez = w_bez(iv);
[y, w_skal] = dodaj_sum(x_ref, w_bez, 6);

fcs = [25 40 100];
Y1 = zeros(numel(y), 3);  Y2 = zeros(numel(y), 3);
for i = 1:3
    Y1(:,i) = filtri_ma1(y, fs, fcs(i));
    Y2(:,i) = filtri_ma2(y, fs, fcs(i));
end
i40 = 2;
[~, b1, a1] = filtri_ma1(y, fs, 40);
[~, b2]     = filtri_ma2(y, fs, 40);
fprintf('MA2: %d koeficijenata, kasnjenje %d odbiraka (%.2f s, nadoknadjeno); MA1: %d + %d\n', ...
    numel(b2), (numel(b2)-1)/2, (numel(b2)-1)/2/fs, numel(b1), numel(a1));

c1 = 'b';  c2 = [0.6 0 0.6];

[H1, f] = freqz(b1, a1, 2^14, fs);
H2      = freqz(b2, 1,  2^14, fs);
figA = figure;
subplot(3,1,1)
plot(f, abs(H1).^2, 'Color', c1, 'LineWidth', 1.5), hold on
plot(f, abs(H2), 'Color', c2, 'LineWidth', 1.5)
xline(40, ':'), yline(0.5, ':'), hold off, grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Odziv, fc = 40 Hz: MA1 (|H|^2, filtfilt) i MA2 (|H|, FIR red 1000)')
legend('MA1: Butterworth, postepena ivica', 'MA2: FIR, oštra ivica', 'Location', 'northeast')

subplot(3,1,2)
plot(f, abs(H1).^2, 'Color', c1, 'LineWidth', 1.5), hold on
plot(f, abs(H2), 'Color', c2, 'LineWidth', 1.5)
xline(40, ':'), yline(0.5, ':'), hold off, grid on
xlim([34 46]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Uvećano oko 40 Hz: obe krive prolaze kroz 0,5 na 40 Hz')

subplot(3,1,3)
K  = round(0.1*fs);
d  = zeros(2*K+1, 1);  d(K+1) = 1;
h1 = filtfilt(b1, a1, d);
D2 = (numel(b2)-1)/2;
h2 = b2(D2+1-K : D2+1+K);
t_h = (-K:K)' / fs * 1000;
plot(t_h, h1, 'Color', c1, 'LineWidth', 1.5), hold on
plot(t_h, h2, 'Color', c2, 'LineWidth', 1.5), hold off, grid on
xlabel('Vreme (ms)'), ylabel('Impulsni odziv h[n]')
title('Impulsni odziv (centriran): oštra ivica u frekvenciji = dugo titranje u vremenu')
legend('MA1', 'MA2', 'Location', 'northeast')

pre_   = round(0.3*fs);  posle_ = round(0.6*fs);
kand   = find(tipR == 1 & R/fs > 5 & R/fs < 55);
P_ok   = zeros(numel(kand), 1);
for j = 1:numel(kand)
    P_ok(j) = mean(w_skal(R(kand(j)) - pre_ : R(kand(j)) + posle_).^2);
end
[~, jm] = min(P_ok);  [~, jb] = max(P_ok);
izbor  = [kand(jm), kand(jb)];
opis_o = {'Najmirniji', 'Najbučniji'};
fprintf('Otkucaji za prikaz: najmirniji na %.2f s, najbucniji na %.2f s\n', ...
    R(izbor(1))/fs, R(izbor(2))/fs);

figB = figure;
axB = gobjects(2,2);
for m = 1:2
    k  = izbor(m);
    os = R(k) - pre_ : R(k) + posle_;
    t_ms = (os - R(k)) / fs * 1000;
    axB(1,m) = subplot(2,2,m);
    plot(t_ms, y(os), 'Color', [0.85 0.4 0]), hold on
    plot(t_ms, x_ref(os), 'k', 'LineWidth', 2)
    xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
    hold off, grid on
    ylabel('Amplituda (mV)')
    title(sprintf('%s otkucaj (%.1f s; šum %.3f mV ef.): ULAZ', opis_o{m}, R(k)/fs, ...
        sqrt(mean(w_skal(os).^2))))
    axB(2,m) = subplot(2,2,2+m);
    plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
    plot(t_ms, Y1(os,i40), 'Color', c1, 'LineWidth', 1.1)
    plot(t_ms, Y2(os,i40), 'Color', c2, 'LineWidth', 1.1)
    xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
    hold off, grid on
    xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
    title('POSLE MA1 i MA2 (fc = 40 Hz)')
end
linkaxes(axB(:), 'y')
legend(axB(1,2), 'ulaz (sa šumom)', 'referenca', 'Location', 'best')
legend(axB(2,2), 'referenca', 'MA1 (Butterworth)', 'MA2 (FIR)', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figC = figure;
axC(1) = subplot(2,1,1);
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
plot(tm(prikaz), Y1(prikaz,i40) - x_ref(prikaz), 'Color', c1), hold off, grid on
ylabel('Greška (mV)'), title('Greška posle MA1, fc = 40 Hz (siva: dodati šum)')
axC(2) = subplot(2,1,2);
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
plot(tm(prikaz), Y2(prikaz,i40) - x_ref(prikaz), 'Color', c2), hold off, grid on
ylabel('Greška (mV)'), title('Greška posle MA2, fc = 40 Hz (siva: dodati šum)')
linkaxes(axC, 'xy')
xlabel(axC(2), 'Vreme (s)')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
ws = w_skal(sred);  xs = x_ref(sred);
fprintf('RMSE pre filtriranja: %.4f mV\n', rmse(y));
for i = 1:3
    fc = fcs(i);
    ostra = sqrt(snaga(ws, fs, 0, fc) + snaga(xs, fs, fc, Inf));
    fprintf('fc = %3d Hz: MA1 = %.4f mV | MA2 = %.4f mV | ostra ivica (racun) = %.4f mV\n', ...
        fc, rmse(Y1(:,i)), rmse(Y2(:,i)), ostra);
end

exportgraphics(figA, 'rezultati/ma2_odziv.png', 'Resolution', 300);
exportgraphics(figB, 'rezultati/ma2_otkucaji.png', 'Resolution', 300);
exportgraphics(figC, 'rezultati/ma2_greska.png', 'Resolution', 300);

function P = snaga(s, fs, f1, f2)
    s  = s(:);  N = numel(s);
    X2 = abs(fft(s)).^2 / N^2;
    f  = (0:N-1)' * fs / N;
    f  = min(f, fs - f);
    P  = sum(X2(f >= f1 & f < f2));
end
