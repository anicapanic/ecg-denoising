% TEST_MA1  Metoda MA1 za granicne frekvencije 25, 40 i 100 Hz.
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
w_orig = w(iv);
w_bez  = w_bez(iv);
[y, w_skal] = dodaj_sum(x_ref, w_bez, 6);

fcs  = [25 40 100];
boje = {'r', 'b', [0 0.6 0]};
Y = zeros(numel(y), 3);  B = cell(1,3);  A = cell(1,3);
for i = 1:3
    [Y(:,i), B{i}, A{i}] = filtri_ma1(y, fs, fcs(i));
end

L = 8*fs;
[Px, f] = pwelch(x_ref - mean(x_ref), hamming(L), L/2, [], fs);
Pw      = pwelch(w_skal,              hamming(L), L/2, [], fs);
figA = figure;
axA(1) = subplot(2,1,1);
plot(f, 10*log10(Px), 'k'), hold on
plot(f, 10*log10(Pw), 'Color', [0.85 0.4 0]), hold off, grid on
xline(fcs, ':')
ylabel('PSD (dB/Hz)')
title('Spektralna gustina snage: referentni EKG i mišićni šum bez drifta (SNR = 6 dB)')
legend('EKG (referenca)', 'mišićni šum (ma, bez drifta)', 'Location', 'northeast')
axA(2) = subplot(2,1,2);
for i = 1:3
    [H, fh] = freqz(B{i}, A{i}, 2^14, fs);
    plot(fh, abs(H).^2, 'Color', boje{i}, 'LineWidth', 1.5), hold on
end
yline(0.5, ':'), hold off, grid on
ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|^2')
title('Odziv MA1 (Butterworth NF, red 2, filtfilt: |H|^2)')
legend('fc = 25 Hz', 'fc = 40 Hz', 'fc = 100 Hz', 'Location', 'northeast')
linkaxes(axA, 'x'), xlim([0 180])

pre_   = round(0.3*fs);  posle_ = round(0.6*fs);
kand   = find(tipR == 1 & R/fs > 5 & R/fs < 55);
P_ok   = zeros(numel(kand), 1);
for j = 1:numel(kand)
    P_ok(j) = mean(w_skal(R(kand(j)) - pre_ : R(kand(j)) + posle_).^2);
end
[~, jm] = min(P_ok);  [~, jb] = max(P_ok);
izbor  = [kand(jm), kand(jb)];
opis_o = {'Najmirniji', 'Najbučniji'};
fprintf('Otkucaji za prikaz: najmirniji na %.2f s (sum %.4f mV ef.), najbucniji na %.2f s (sum %.4f mV ef.)\n', ...
    R(izbor(1))/fs, sqrt(P_ok(jm)), R(izbor(2))/fs, sqrt(P_ok(jb)));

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
    for i = 1:3
        plot(t_ms, Y(os,i), 'Color', boje{i}, 'LineWidth', 1.1)
    end
    xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
    hold off, grid on
    xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
    title('POSLE MA1')
end
linkaxes(axB(:), 'y')
legend(axB(1,2), 'ulaz (sa šumom)', 'referenca', 'Location', 'best')
legend(axB(2,2), 'referenca', 'MA1, fc = 25 Hz', 'MA1, fc = 40 Hz', ...
    'MA1, fc = 100 Hz', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figC = figure;
axC = gobjects(1,3);
for i = 1:3
    axC(i) = subplot(3,1,i);
    plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
    plot(tm(prikaz), Y(prikaz,i) - x_ref(prikaz), 'Color', boje{i}), hold off, grid on
    ylabel('Greška (mV)')
    title(sprintf('Greška posle MA1, fc = %d Hz (siva: pre filtriranja = dodati šum)', fcs(i)))
end
linkaxes(axC, 'xy')
xlabel(axC(3), 'Vreme (s)')

figD = figure;
plot(tm, w_orig, 'Color', [0.75 0.75 0.75]), hold on
plot(tm, w_orig - w_bez, 'k', 'LineWidth', 1.5), hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Snimak mišićnog šuma (ma) i iz njega uklonjen drift (komponente sporije od 0,67 Hz)')
legend('snimak ma iz baze (original)', 'uklonjen drift (sporije od 0,67 Hz = 40 otkucaja/min)', ...
    'Location', 'best')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
fprintf('Udeo snage ispod 0,67 Hz u snimku ma: pre uklanjanja %.0f %%, posle %.1f %%\n', ...
    100 * snaga(w_orig - mean(w_orig), fs, 0, 0.67) / snaga(w_orig - mean(w_orig), fs, 0, Inf), ...
    100 * snaga(w_bez, fs, 0, 0.67) / snaga(w_bez, fs, 0, Inf));
fprintf('RMSE pre filtriranja: %.4f mV\n', rmse(y));
ws = w_skal(sred);  xs = x_ref(sred);
for i = 1:3
    fc = fcs(i);
    Pw_ispod = snaga(ws, fs, 0, fc);
    Px_iznad = snaga(xs, fs, fc, Inf);
    fprintf(['fc = %3d Hz: iznad fc je %4.1f %% snage suma | NF sa ostrom ivicom: RMSE ~ %.4f mV' ...
        ' | MA1: RMSE = %.4f mV\n'], fc, 100 * (1 - Pw_ispod / snaga(ws, fs, 0, Inf)), ...
        sqrt(Pw_ispod + Px_iznad), rmse(Y(:,i)));
end

exportgraphics(figA, 'rezultati/ma1_spektar_odziv.png', 'Resolution', 300);
exportgraphics(figB, 'rezultati/ma1_otkucaji.png', 'Resolution', 300);
exportgraphics(figC, 'rezultati/ma1_greska.png', 'Resolution', 300);
exportgraphics(figD, 'rezultati/ma1_drift_iz_ma.png', 'Resolution', 300);

function P = snaga(s, fs, f1, f2)
    s  = s(:);  N = numel(s);
    X2 = abs(fft(s)).^2 / N^2;
    f  = (0:N-1)' * fs / N;
    f  = min(f, fs - f);
    P  = sum(X2(f >= f1 & f < f2));
end
