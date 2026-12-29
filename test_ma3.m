% TEST_MA3  Metoda MA3 u poredjenju sa MA1.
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

fcs    = [25 40 100];
duzine = [29 17 7];
red    = 4;
Y1 = zeros(numel(y), 3);  Y3 = zeros(numel(y), 3);
for i = 1:3
    Y1(:,i) = filtri_ma1(y, fs, fcs(i));
    Y3(:,i) = filtri_ma3(y, red, duzine(i));
end
i40 = 2;

f05 = zeros(1, 3);
for i = 1:3
    Bsg = sgolay(red, duzine(i));
    h3  = Bsg((duzine(i)+1)/2, :);
    [H3i, fi] = freqz(h3, 1, 2^14, fs);
    f05(i) = fi(find(abs(H3i) < 0.5, 1));
    fprintf('MA3, prozor %2d odbiraka (%.1f ms): odziv 0,5 na %.1f Hz (MA1: %d Hz)\n', ...
        duzine(i), duzine(i)/fs*1000, f05(i), fcs(i));
end

Y1j = zeros(numel(y), 3);
for i = 1:3
    Y1j(:,i) = filtri_ma1(y, fs, f05(i));
end

c1 = 'b';  c3 = [0 0.6 0.3];

[~, b1, a1] = filtri_ma1(y, fs, 40);
Bsg = sgolay(red, duzine(i40));
h3  = Bsg((duzine(i40)+1)/2, :);
[H1, f] = freqz(b1, a1, 2^14, fs);
H3      = freqz(h3, 1,  2^14, fs);
figA = figure;
subplot(2,1,1)
plot(f, abs(H1).^2, 'Color', c1, 'LineWidth', 1.5), hold on
plot(f, abs(H3), 'Color', c3, 'LineWidth', 1.5)
yline(0.5, ':'), hold off, grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title(sprintf('Odziv: MA1 (|H|^2, filtfilt, 40 Hz) i MA3 (Savitzky-Golay, red %d, prozor %d odbiraka)', ...
    red, duzine(i40)))
legend('MA1: Butterworth', 'MA3: Savitzky-Golay', 'Location', 'northeast')

subplot(2,1,2)
K  = round(0.1*fs);
d  = zeros(2*K+1, 1);  d(K+1) = 1;
h1 = filtfilt(b1, a1, d);
h3c = zeros(2*K+1, 1);
M3  = (duzine(i40)-1)/2;
h3c(K+1-M3 : K+1+M3) = h3;
t_h = (-K:K)' / fs * 1000;
plot(t_h, h1, 'Color', c1, 'LineWidth', 1.5), hold on
stem(t_h, h3c, 'Color', c3, 'LineWidth', 1.2, 'Marker', '.'), hold off, grid on
xlim([-50 50])
xlabel('Vreme (ms)'), ylabel('Impulsni odziv h[n]')
title(sprintf('Impulsni odziv (centriran): MA3 ima samo %d koeficijenata', duzine(i40)))
legend('MA1', 'MA3', 'Location', 'northeast')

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
    plot(t_ms, Y3(os,i40), 'Color', c3, 'LineWidth', 1.1)
    xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
    hold off, grid on
    xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
    title('POSLE MA1 i MA3 (granica ~40 Hz)')
end
linkaxes(axB(:), 'y')
legend(axB(1,2), 'ulaz (sa šumom)', 'referenca', 'Location', 'best')
legend(axB(2,2), 'referenca', 'MA1 (Butterworth)', 'MA3 (Savitzky-Golay)', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figC = figure;
axC(1) = subplot(2,1,1);
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
plot(tm(prikaz), Y1(prikaz,i40) - x_ref(prikaz), 'Color', c1), hold off, grid on
ylabel('Greška (mV)'), title('Greška posle MA1, fc = 40 Hz (siva: dodati šum)')
axC(2) = subplot(2,1,2);
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
plot(tm(prikaz), Y3(prikaz,i40) - x_ref(prikaz), 'Color', c3), hold off, grid on
ylabel('Greška (mV)'), title(sprintf('Greška posle MA3, red %d, prozor %d odbiraka (siva: dodati šum)', ...
    red, duzine(i40)))
linkaxes(axC, 'xy')
xlabel(axC(2), 'Vreme (s)')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
fprintf('RMSE pre filtriranja: %.4f mV\n', rmse(y));
for i = 1:3
    fprintf(['granica ~%3d Hz: MA1 (%3d Hz) = %.4f mV | MA1 na granici MA3 (%.1f Hz) = %.4f mV' ...
        ' | MA3 = %.4f mV\n'], fcs(i), fcs(i), rmse(Y1(:,i)), f05(i), rmse(Y1j(:,i)), rmse(Y3(:,i)));
end
k  = izbor(1);  os = R(k) - 10 : R(k) + 10;
fprintf(['Vrh R na najmirnijem otkucaju (granica ~40 Hz): referenca %.3f mV | MA1 (40 Hz) %.3f mV' ...
    ' | MA1 (%.1f Hz) %.3f mV | MA3 %.3f mV\n'], max(x_ref(os)), max(Y1(os,i40)), ...
    f05(i40), max(Y1j(os,i40)), max(Y3(os,i40)));

exportgraphics(figA, 'rezultati/ma3_odziv.png', 'Resolution', 300);
exportgraphics(figB, 'rezultati/ma3_otkucaji.png', 'Resolution', 300);
exportgraphics(figC, 'rezultati/ma3_greska.png', 'Resolution', 300);
