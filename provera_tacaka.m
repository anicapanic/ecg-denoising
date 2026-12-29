% PROVERA_TACAKA  Usrednjen cist otkucaj po zapisu i tipu otkucaja, sa mernim tackama.
addpath('src')
tacke = st_tacke();

slova = {'N', 'L', 'R'};
trajanje = 300;
izlaz = fullfile('rezultati', 'st_tacke');
if ~exist(izlaz, 'dir'), mkdir(izlaz); end

for i = 1:size(tacke, 1)
    z = tacke(i, 1);  tp = tacke(i, 2);
    ime = sprintf('data/mitdb/%d', z);
    [sig, fs, ~, opis] = ucitaj_ekg(ime, trajanje);
    x = sig(:, strcmp(opis, 'MLII'));
    [idx, tip, jeOtk] = ucitaj_anotacije(ime);
    uOpsegu = idx <= numel(x);
    x = ukloni_baznu_liniju(x, idx(jeOtk & uOpsegu), fs);

    pre = round(0.250 * fs);  posle = round(0.400 * fs);
    R = idx(tip == tp & uOpsegu);
    R = R(R > pre & R + posle <= numel(x));
    otk = zeros(numel(R), pre + posle + 1);
    for k = 1:numel(R)
        otk(k, :) = x(R(k) - pre : R(k) + posle);
    end
    prosek = mean(otk, 1);
    t_ms = (-pre:posle) / fs * 1000;

    f = figure('Visible', 'off', 'Position', [100 100 1100 500]);
    plot(t_ms, otk(1:min(30, end), :)', 'Color', [0.75 0.75 0.75]), hold on
    plot(t_ms, prosek, 'k', 'LineWidth', 2)
    yline(0, 'b:')
    if ~isnan(tacke(i, 3))
        on = tacke(i, 3);  J = tacke(i, 4);
        xline(on, 'g', 'LineWidth', 1.5)
        xline(J, 'm', 'LineWidth', 1.5)
        xline(J + 60, 'm--', 'LineWidth', 1.5)
        [~, iOn] = min(abs(t_ms - on));
        [~, iJ]  = min(abs(t_ms - J));
        [~, iJ6] = min(abs(t_ms - (J + 60)));
        fprintf('Zapis %d (%s, %d otk.): ST(J) = %5.0f uV, ST(J+60) = %5.0f uV\n', ...
            z, slova{tp}, numel(R), 1000*(prosek(iJ) - prosek(iOn)), ...
            1000*(prosek(iJ6) - prosek(iOn)));
    else
        fprintf('Zapis %d (%s, %d otk.): tacke jos nisu ocitane\n', z, slova{tp}, numel(R));
    end
    hold off, grid on, grid minor
    xticks(-250:20:400), xlim([-250 400])
    xlabel('Vreme u odnosu na anotaciju otkucaja (ms)')
    ylabel('Amplituda (mV)')
    title(sprintf('Zapis %d, tip %s: prosek %d otkucaja i merne tacke', ...
        z, slova{tp}, numel(R)))
    exportgraphics(f, fullfile(izlaz, sprintf('provera_%d_%s.png', z, slova{tp})), ...
        'Resolution', 300);
    close(f)
end
disp('Gotovo: slike provera_*.png su u rezultati/st_tacke')
