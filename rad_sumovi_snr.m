% RAD_SUMOVI_SNR  Zapis 100 sa svakom vrstom suma na cetiri nivoa SNR (Slike 5.1-5.4).
addpath('src')

z = 100;  trajanje = 300;  snr_lista = [18 12 6 0];  prikaz = [5 15];
sumovi = ["bw" "ma" "em" "50hz"];
naziv  = ["drift bazne linije (bw)" "mišićni šum (ma)" ...
          "pomeranje elektroda (em)" "mrežna smetnja 50 Hz"];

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

t = (0:N-1)' / fs;
p = t >= prikaz(1) & t < prikaz(2);

Y = cell(numel(sumovi), numel(snr_lista));
for i = 1:numel(sumovi)
    w = sum_kao_eksperiment(sumovi(i), N, fs, trajanje);
    for k = 1:numel(snr_lista)
        Y{i,k} = dodaj_sum(x_ref, w, snr_lista(k));
    end
end
ymin = min(cellfun(@(y) min(y(p)), Y(:)));
ymax = max(cellfun(@(y) max(y(p)), Y(:)));
yl = [floor(ymin*10), ceil(ymax*10)] / 10;
fprintf('Zajednicka y-osa: %.1f do %.1f mV\n', yl(1), yl(2));

fprintf('\n%-5s %s\n', 'sum', 'zadati SNR -> stvarni SNR u prikazanih 10 s (dB)');
for i = 1:numel(sumovi)
    f = figure('WindowStyle', 'docked');
    tl = tiledlayout(f, numel(snr_lista), 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    snr_prikaz = zeros(size(snr_lista));
    for k = 1:numel(snr_lista)
        y = Y{i,k};
        m = mere(x_ref(p), y(p), y(p), fs, 0);
        snr_prikaz(k) = m.SNR_ul;

        ax = nexttile(tl);
        plot(ax, t(p), y(p), 'Color', [0.85 0.4 0]), hold(ax, 'on')
        plot(ax, t(p), x_ref(p), 'k', 'LineWidth', 1)
        hold(ax, 'off'), grid(ax, 'on')
        ylim(ax, yl),  xlim(ax, prikaz)
        ylabel(ax, 'Amplituda (mV)')
        title(ax, sprintf('Zadati SNR = %d dB (u prikazanih 10 s: %.1f dB)', ...
            snr_lista(k), snr_prikaz(k)))
        if k == 1
            legend(ax, 'EKG + šum (ulaz u metode)', 'referenca (čist EKG)', ...
                'Location', 'eastoutside')
        else
            legend(ax, 'EKG + šum', 'referenca', 'Location', 'eastoutside')
        end
        if k == numel(snr_lista), xlabel(ax, 'Vreme (s)'), end
    end
    title(tl, sprintf('Zapis %d, %s', z, naziv(i)))
    fprintf('%-5s %s\n', sumovi(i), strjoin(compose('%d -> %.2f', [snr_lista; snr_prikaz]'), ' | '));

    zarez(f);
    exportgraphics(f, fullfile('rezultati', sprintf('rad_sum_%s_snr.png', sumovi(i))), ...
        'Resolution', 600);
end
disp('Gotovo: slike rad_sum_*_snr.png su u folderu rezultati')

function w = sum_kao_eksperiment(s, N, fs, trajanje)
    switch s
        case "ma"
            w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
            w = filtri_bw3(w(:,1), fs);
            w = w(round(5*fs) + (1:N)');
        case "50hz"
            w = generisi_50hz(N, fs);
        otherwise
            w = ucitaj_ekg(['data/nstdb/' char(s)], trajanje);
            w = w(1:N, 1);
    end
end
