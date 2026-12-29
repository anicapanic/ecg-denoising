% PROVERA_REFERENCE  Provera referentnog signala na 17 zapisa.
addpath('src')
zapisi   = [100 103 109 113 114 116 119 122 124 205 212 214 219 221 223 233 234];
trajanje = 300;

fprintf('%6s %6s %8s %6s %7s %10s %14s\n', 'zapis', 'otk', 'RR(s)', 'tacke', 'udeo', 'mean(ref)', 'baza min..max');
for z = zapisi
    [x, x_ref, baza, centar, nivo, R, tm] = referenca(z, trajanje);
    fprintf('%6d %6d %8.2f %6d %6.0f%% %10.3f %6.2f..%5.2f\n', z, numel(R), ...
        median(diff(R))/360, numel(centar), 100*numel(centar)/numel(R), ...
        mean(x_ref), min(baza), max(baza));
end

f = figure;
prikazi = [100 212 234];
for k = 1:3
    z = prikazi(k);
    [x, x_ref, baza, centar, nivo, R, tm] = referenca(z, trajanje);
    fs = 360;  p = tm <= 20;  tc = (centar - 1)/fs;  u = tc <= 20;
    subplot(3,1,k)
    plot(tm(p), x(p), 'Color', [0.6 0.6 0.6]), hold on
    plot(tm(p), baza(p), 'r', 'LineWidth', 1.5)
    plot(tc(u), nivo(u), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4)
    hold off, grid on, ylabel('mV')
    title(sprintf('Zapis %d: signal (sivo), bazna linija (crveno), tacke u PR segmentu (crno): %d u 20 s', ...
        z, sum(u)))
end
xlabel('Vreme (s)')
exportgraphics(f, 'rezultati/provera_reference.png', 'Resolution', 150);

function [x, x_ref, baza, centar, nivo, R, tm] = referenca(z, trajanje)
ime = sprintf('data/mitdb/%d', z);
[sig, fs, tm, opis] = ucitaj_ekg(ime, trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, tip, jeOtk] = ucitaj_anotacije(ime);
u = idx <= numel(x);
idx = idx(u);  tip = tip(u);  jeOtk = jeOtk(u);
R = idx(jeOtk);
Tz = st_tacke();  Tz = Tz(Tz(:,1) == z, :);
kN = ismember(tip, Tz(:,2));
[~, red] = ismember(tip(kN), Tz(:,2));
[x_ref, baza, centar, nivo] = ukloni_baznu_liniju(x, idx(kN), fs, Tz(red, 3) - 20);
end
