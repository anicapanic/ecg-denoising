% TEST_BAZNA_LINIJA  Provera funkcije ukloni_baznu_liniju na zapisu 100.
addpath('src')

[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100');
x = sig(:, strcmp(opis, 'MLII'));
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
R = idx(jeOtk & idx <= numel(x));

[y, baza, centar, nivo] = ukloni_baznu_liniju(x, R, fs);

fprintf('Izmereno %d PQ segmenata od %d otkucaja\n', numel(centar), numel(R));
fprintf('Bazna linija: od %.2f do %.2f mV\n', min(baza), max(baza));
fprintf('Srednja vrednost pre: %.3f mV, posle: %.3f mV\n', mean(x), mean(y));

prikaz = tm <= 20;
tc = (centar - 1) / fs;
uprik = tc <= 20;

figure
subplot(2,1,1)
plot(tm(prikaz), x(prikaz)), hold on
plot(tm(prikaz), baza(prikaz), 'r', 'LineWidth', 1.5)
plot(tc(uprik), nivo(uprik), 'ko', 'MarkerFaceColor', 'k')
hold off, grid on
ylabel('Amplituda (mV)')
title('Originalni signal, procenjena bazna linija i nivoi PQ segmenata')
legend('EKG', 'bazna linija (splajn)', 'nivo PQ segmenta', 'Location', 'best')

subplot(2,1,2)
plot(tm(prikaz), y(prikaz)), grid on
yline(0, 'r--')
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Signal posle uklanjanja bazne linije')
