% RAD_OTKUCAJ_SEMA  Delovi EKG otkucaja i merne tacke ST nivoa (Slika 2.1).
addpath('src')

z = 100;  trajanje = 300;  ivica = 5;

ime = sprintf('data/mitdb/%d', z);
[sig, fs, ~, opis] = ucitaj_ekg(ime, trajanje);
x = sig(:, strcmp(opis, 'MLII'));
N = numel(x);
[idx, tip] = ucitaj_anotacije(ime);
u = idx <= N;  idx = idx(u);  tip = tip(u);
Tz = st_tacke();  Tz = Tz(Tz(:,1) == z, :);
kN = ismember(tip, Tz(:,2));
[~, red] = ismember(tip(kN), Tz(:,2));
x_ref = ukloni_baznu_liniju(x, idx(kN), fs, Tz(red, 3) - 20);

pre_ = round(0.3*fs);  posle_ = round(0.6*fs);
Rn = idx(kN);
Rn = Rn(Rn/fs > ivica & Rn/fs < trajanje - ivica & Rn - pre_ >= 1 & Rn + posle_ <= N);
otk = zeros(numel(Rn), pre_ + posle_ + 1);
for k = 1:numel(Rn)
    otk(k, :) = x_ref(Rn(k) - pre_ : Rn(k) + posle_);
end
p = mean(otk, 1);
t = (-pre_:posle_) / fs * 1000;
fprintf('Usrednjeno %d otkucaja (zapis %d, %d-%d s)\n', numel(Rn), z, ivica, trajanje - ivica);

t_on = Tz(1,3);  t_J = Tz(1,4);  t_60 = t_J + 60;
v = @(tt) interp1(t, p, tt);
nivo = v(t_on);

vrh = @(t1, t2, znak) najveci(t, p, t1, t2, znak);
[tP, aP] = vrh(-300, t_on - 10, +1);
[tQ, aQ] = vrh(t_on, -5, -1);
[tR, aR] = vrh(-20, 20, +1);
[tS, aS] = vrh(5, t_J, -1);
[tT, aT] = vrh(t_60, 500, +1);
fprintf('Vrhovi (ms): P %.0f, Q %.0f, R %.0f, S %.0f, T %.0f\n', tP, tQ, tR, tS, tT);
fprintf('ST(J) na proseku = %.0f uV (referentni nivo %.3f mV)\n', 1000*(v(t_J) - nivo), nivo);

f = figure('WindowStyle', 'docked');
ax = axes(f);  hold(ax, 'on')
yl = [-0.45 1.45];
patch(ax, [t_on t_J t_J t_on], [yl(1) yl(1) yl(2) yl(2)], [0.9 0.9 1], ...
    'EdgeColor', 'none', 'DisplayName', 'QRS kompleks');
plot(ax, t, otk(1:min(30, end), :)', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
plot(ax, t, p, 'k', 'LineWidth', 2, 'DisplayName', 'usrednjen otkucaj');
yline(ax, nivo, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1, ...
    'DisplayName', 'referentni nivo (početak QRS-a)');
xline(ax, t_on, 'g', 'LineWidth', 1.5, 'DisplayName', 'početak QRS-a');
xline(ax, t_J,  'm', 'LineWidth', 1.5, 'DisplayName', 'J tačka');
xline(ax, t_60, 'm--', 'LineWidth', 1.5, 'DisplayName', 'J + 60 ms');

fs_n = 14;
text(ax, tP, aP + 0.07, 'P', 'FontSize', fs_n, 'FontWeight', 'bold', 'HorizontalAlignment', 'center')
text(ax, tQ, aQ - 0.07, 'Q', 'FontSize', fs_n, 'FontWeight', 'bold', 'HorizontalAlignment', 'center')
text(ax, tR + 12, aR, 'R', 'FontSize', fs_n, 'FontWeight', 'bold')
text(ax, tS, aS - 0.07, 'S', 'FontSize', fs_n, 'FontWeight', 'bold', 'HorizontalAlignment', 'center')
text(ax, tT, aT + 0.07, 'T', 'FontSize', fs_n, 'FontWeight', 'bold', 'HorizontalAlignment', 'center')

yST = 0.32;  t_kraj = 200;
annotation_strelica(ax, t_J, t_kraj, yST)
text(ax, t_60 + 8, yST + 0.06, 'ST segment', 'FontSize', 12, 'HorizontalAlignment', 'left')

plot(ax, [t_J t_J] + 3, [nivo v(t_J)], 'r', 'LineWidth', 2.5, 'DisplayName', 'ST nivo u J tački (meri se)');

hold(ax, 'off'), grid(ax, 'on')
xlim(ax, [-300 600]),  ylim(ax, yl)
xlabel(ax, 'Vreme u odnosu na R zubac (ms)')
ylabel(ax, 'Amplituda (mV)')
title(ax, sprintf('Delovi EKG otkucaja: usrednjen čist otkucaj, zapis %d, odvod MLII (%d otkucaja)', ...
    z, numel(Rn)))
legend(ax, 'Location', 'northeast')
set(ax, 'FontSize', 12)

zarez(f);
exportgraphics(f, fullfile('rezultati', 'rad_otkucaj_sema.png'), 'Resolution', 600);
disp('Gotovo: rezultati/rad_otkucaj_sema.png')

function [tv, av] = najveci(t, p, t1, t2, znak)
    u = t >= t1 & t <= t2;
    tu = t(u);  pu = p(u);
    [~, i] = max(znak * pu);
    tv = tu(i);  av = pu(i);
end

function annotation_strelica(ax, t1, t2, y)
    plot(ax, [t1 t2], [y y], 'k', 'LineWidth', 1.2, 'HandleVisibility', 'off')
    plot(ax, t2, y, 'k>', 'MarkerFaceColor', 'k', 'MarkerSize', 6, 'HandleVisibility', 'off')
    plot(ax, t1, y, 'k|', 'MarkerSize', 10, 'LineWidth', 1.2, 'HandleVisibility', 'off')
end
