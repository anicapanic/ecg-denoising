% TEST_PRE_POSLE  Signal pre i posle svake metode.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));
x_ref = ukloni_baznu_liniju(x, R, fs);
sred  = tm > 5 & tm < trajanje - 5;
rmse  = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));

w_bw = ucitaj_ekg('data/nstdb/bw', trajanje);
y_bw = dodaj_sum(x_ref, w_bw(:,1), 6);
izlazi_bw = {filtri_bw1(y_bw, fs), filtri_bw2(y_bw, fs), filtri_bw3(y_bw, fs), ...
    filtri_bw4(y_bw, fs), filtri_bw5(y_bw, fs)};
imena_bw  = {'BW1: Butterworth, jedan prolaz (0,5 Hz)', 'BW2: Butterworth, filtfilt (0,5 Hz)', ...
    'BW3: FIR, red 3000 (0,67 Hz)', 'BW4: dvostruki medijan (200 i 600 ms)', ...
    'BW5: wavelet db8, nivo 8 (~0,70 Hz)'};
boje_bw   = {'r', 'b', 'm', [0 0.6 0], [0 0.7 0.7]};

w_pl = generisi_50hz(numel(x_ref), fs);
y_pl = dodaj_sum(x_ref, w_pl, 6);
izlazi_pl = {filtri_pl1(y_pl, fs), filtri_pl2(y_pl, fs), filtri_pl3(y_pl, fs)};
imena_pl  = {'PL1: IIR notch, Q = 30, filtfilt', 'PL2: FIR nepropusnik 48-52 Hz, red 1000', ...
    'PL3: adaptivni LMS, Q = 30'};
boje_pl   = {'b', 'm', [0.85 0.4 0]};

prikaz = tm >= 5 & tm <= 15;
figure
ax = gobjects(1, 6);
ax(1) = subplot(6,1,1);
plot(tm(prikaz), y_bw(prikaz), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz), x_ref(prikaz), 'k'), hold off, grid on
title(sprintf('PRE: EKG sa driftom, SNR = 6 dB (RMSE = %.3f mV)', rmse(y_bw)))
legend('ulaz', 'referenca', 'Location', 'eastoutside')
for i = 1:5
    ax(i+1) = subplot(6,1,i+1);
    plot(tm(prikaz), x_ref(prikaz), 'k'), hold on
    plot(tm(prikaz), izlazi_bw{i}(prikaz), 'Color', boje_bw{i}), hold off, grid on
    title(sprintf('POSLE %s (RMSE = %.3f mV)', imena_bw{i}, rmse(izlazi_bw{i})))
    legend('referenca', 'izlaz', 'Location', 'eastoutside')
end
linkaxes(ax, 'xy')
ylabel(ax(4), 'Amplituda (mV)'), xlabel(ax(6), 'Vreme (s)')

prikaz = tm >= 24 & tm <= 27;
figure
ax = gobjects(1, 4);
ax(1) = subplot(4,1,1);
plot(tm(prikaz), y_pl(prikaz), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(prikaz), x_ref(prikaz), 'k'), hold off, grid on
title(sprintf('PRE: EKG sa smetnjom 50 Hz, SNR = 6 dB (RMSE = %.4f mV)', rmse(y_pl)))
legend('ulaz', 'referenca', 'Location', 'eastoutside')
for i = 1:3
    ax(i+1) = subplot(4,1,i+1);
    plot(tm(prikaz), x_ref(prikaz), 'k'), hold on
    plot(tm(prikaz), izlazi_pl{i}(prikaz), 'Color', boje_pl{i}), hold off, grid on
    title(sprintf('POSLE %s (RMSE = %.4f mV)', imena_pl{i}, rmse(izlazi_pl{i})))
    legend('referenca', 'izlaz', 'Location', 'eastoutside')
end
linkaxes(ax, 'xy')
ylabel(ax(3), 'Amplituda (mV)'), xlabel(ax(4), 'Vreme (s)')
