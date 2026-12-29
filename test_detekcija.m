% TEST_DETEKCIJA  Provera detektora otkucaja i ocene detekcije.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, tip, jeOtk] = ucitaj_anotacije('data/mitdb/100');
uzmi = jeOtk & idx <= numel(x);
Rann = idx(uzmi);
x_ref = ukloni_baznu_liniju(x, Rann, fs);
w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
w_bez = filtri_bw3(w(:,1), fs);
w_bez = w_bez(round(5*fs) + (1:numel(x_ref))');
y = dodaj_sum(x_ref, w_bez, 6);

S = {x, x_ref, y, filtri_ma1(y, fs, 40), filtri_ma2(y, fs, 40), ...
     filtri_ma3(y, 4, 17), filtri_ma4(y)};
ime = {'originalni zapis (sa driftom)', 'referenca (cist)', 'sum ma, 6 dB', ...
       'posle MA1 (40 Hz)', 'posle MA2 (40 Hz)', 'posle MA3 (SG)', 'posle MA4 (wavelet)'};

fprintf('Otkucaja u anotacijama (5-55 s): %d\n', sum(Rann/fs > 5 & Rann/fs < 55));
fprintf('%-30s %5s %4s %4s %8s %8s\n', 'signal', 'TP', 'FN', 'FP', 'Se (%)', '+P (%)');
D = cell(size(S));  O = cell(size(S));  I = cell(size(S));
for i = 1:numel(S)
    [D{i}, I{i}] = detekcija_r(S{i}, fs);
    O{i} = oceni_detekciju(D{i}, Rann, fs, 0.150, 5, 55);
    fprintf('%-30s %5d %4d %4d %8.2f %8.2f\n', ime{i}, O{i}.TP, O{i}.FN, O{i}.FP, O{i}.Se, O{i}.PP);
end

dd = zeros(numel(D{2}), 1);
for k = 1:numel(D{2}), dd(k) = min(abs(Rann - D{2}(k))); end
fprintf('Referenca: odstupanje detekcije od anotacije: srednje %.1f ms, najvece %.1f ms\n', ...
    mean(dd)/fs*1000, max(dd)/fs*1000);

prikaz = tm >= 10 & tm <= 15;
figA = figure;
axA(1) = subplot(3,1,1);
plot(tm(prikaz), x_ref(prikaz), 'k'), hold on
a = Rann(Rann/fs >= 10 & Rann/fs <= 15);  dt = D{2}(D{2}/fs >= 10 & D{2}/fs <= 15);
plot(a/fs, x_ref(a), 'bx', 'MarkerSize', 10, 'LineWidth', 1.5)
plot(dt/fs, x_ref(dt), 'ro', 'MarkerSize', 8, 'LineWidth', 1.2), hold off, grid on
ylabel('mV'), title('Referenca (cist EKG): anotacije (x) i detekcije (o)')
legend('EKG', 'anotacija', 'detekcija', 'Location', 'northeast')
axA(2) = subplot(3,1,2);
plot(tm(prikaz), I{2}.xf(prikaz), 'k'), grid on
ylabel('mV'), title('Posle propusnika opsega 5-15 Hz')
axA(3) = subplot(3,1,3);
plot(tm(prikaz), I{2}.mwi(prikaz), 'k'), hold on
u = I{2}.lok/fs >= 10 & I{2}.lok/fs <= 15;
stairs(I{2}.lok(u)/fs, I{2}.thr1(u), 'r--', 'LineWidth', 1.2), hold off, grid on
ylabel('(mV/s)^2'), xlabel('Vreme (s)')
title('Posle izvoda, kvadriranja i integratora (150 ms); isprekidano: prag THR1')
linkaxes(axA, 'x')

prikaz = tm >= 28 & tm <= 40;
figB = figure;
for m = 1:2
    j = [3 4];  j = j(m);
    axB(m) = subplot(2,1,m);
    plot(tm(prikaz), S{j}(prikaz), 'Color', [0.85 0.4 0]), hold on
    plot(tm(prikaz), x_ref(prikaz), 'k', 'LineWidth', 1.2)
    dt = D{j}(D{j}/fs >= 28 & D{j}/fs <= 40);
    plot(dt/fs, S{j}(dt), 'ro', 'MarkerSize', 7, 'LineWidth', 1.2)
    lz = O{j}.lazni(O{j}.lazni/fs >= 28 & O{j}.lazni/fs <= 40);
    pr = O{j}.propusteni(O{j}.propusteni/fs >= 28 & O{j}.propusteni/fs <= 40);
    plot([lz/fs; NaN], [S{j}(lz); NaN], 'ms', 'MarkerSize', 12, 'LineWidth', 2)
    plot([pr/fs; NaN], [x_ref(pr); NaN], 'bd', 'MarkerSize', 12, 'LineWidth', 2), hold off, grid on
    ylabel('mV')
    title(sprintf('%s: detekcije (o), lazne (kvadrat), propustene (romb); Se = %.1f %%, +P = %.1f %%', ...
        ime{j}, O{j}.Se, O{j}.PP))
end
legend(axB(1), 'signal', 'referenca', 'detekcija', 'lazna', 'propustena', 'Location', 'northeast')
linkaxes(axB, 'xy'), xlabel(axB(2), 'Vreme (s)')

exportgraphics(figA, 'rezultati/detekcija_koraci.png', 'Resolution', 300);
exportgraphics(figB, 'rezultati/detekcija_sum.png', 'Resolution', 300);
