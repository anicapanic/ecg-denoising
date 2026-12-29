% PROSECNI_OTKUCAJI  Usrednjen cist otkucaj za svaki od 17 zapisa.
addpath('src')
zapisi = [100 103 109 113 114 116 119 122 124 205 212 214 219 221 223 233 234];
trajanje = 300;
izlaz = fullfile('rezultati', 'st_tacke');
if ~exist(izlaz, 'dir'), mkdir(izlaz); end

for z = zapisi
    ime = sprintf('data/mitdb/%d', z);
    [sig, fs, ~, opis] = ucitaj_ekg(ime, trajanje);
    x = sig(:, strcmp(opis, 'MLII'));
    [idx, tip, jeOtk] = ucitaj_anotacije(ime);
    uOpsegu = idx <= numel(x);
    x = ukloni_baznu_liniju(x, idx(jeOtk & uOpsegu), fs);

    pre  = round(0.250 * fs);
    posle = round(0.400 * fs);
    klasaN = [1 2 3 34 11];
    R = idx(ismember(tip, klasaN) & uOpsegu);
    R = R(R > pre & R + posle <= numel(x));

    otk = zeros(numel(R), pre + posle + 1);
    for k = 1:numel(R)
        otk(k, :) = x(R(k) - pre : R(k) + posle);
    end
    prosek = mean(otk, 1);
    t_ms = (-pre:posle) / fs * 1000;

    uKlasiN = ismember(tip, klasaN) & uOpsegu;
    ostali  = jeOtk & uOpsegu & ~uKlasiN;
    fprintf(['Zapis %d: N = %d, L = %d, R = %d, e+j = %d | iskljuceno ' ...
        '(V, A, ostali) = %d | u proseku %d otkucaja\n'], ...
        z, sum(tip(uOpsegu) == 1), sum(tip(uOpsegu) == 2), ...
        sum(tip(uOpsegu) == 3), sum(ismember(tip(uOpsegu), [34 11])), ...
        sum(ostali), numel(R));

    f = figure('Visible', 'off', 'Position', [100 100 1100 500]);
    plot(t_ms, otk(1:min(30, end), :)', 'Color', [0.75 0.75 0.75]), hold on
    plot(t_ms, prosek, 'k', 'LineWidth', 2)
    xline(0, 'r--'), yline(0, 'b:')
    hold off, grid on, grid minor
    xticks(-250:20:400), xlim([-250 400])
    xlabel('Vreme u odnosu na anotaciju otkucaja (ms)')
    ylabel('Amplituda (mV)')
    title(sprintf('Zapis %d: usrednjen cist otkucaj (%d otkucaja klase N)', z, numel(R)))
    exportgraphics(f, fullfile(izlaz, sprintf('prosek_%d.png', z)), 'Resolution', 300);
    close(f)
end
disp('Gotovo: slike su u rezultati/st_tacke')
