% RAD_TABELE_SLIKE  Tabele i Slike 6.5-6.7 iz rezultata eksperimenta.
addpath('src')

S = load(fullfile('rezultati', 'eksperiment.mat'), 'T');
T = S.T;

sumovi     = ["bw" "ma" "em" "50hz"];
naziv_sum  = ["Drift bazne linije (bw)" "Mišićni šum (ma)" ...
              "Pomeranje elektroda (em)" "Mrežna smetnja 50 Hz"];
metode_sum = {["BW1" "BW2" "BW3" "BW4" "BW5"], ["MA1" "MA2" "MA3" "MA4"], ...
              ["BW1" "BW2" "BW3" "BW4" "BW5" "MA1" "MA2" "MA3" "MA4"], ...
              ["PL1" "PL2" "PL3"]};
snr_lista  = [18 12 6 0];
bez        = "bez filtriranja";
xlsx       = fullfile('rezultati', 'rad_tabele.xlsx');
if exist(xlsx, 'file'), delete(xlsx); end

R  = T(T.metoda == "referenca", :);
T1 = table(string(R.zapis), R.TP + R.FN, R.n_N, round(R.Se, 2), round(R.PP, 2), R.FN, R.FP, ...
    'VariableNames', {'zapis', 'otkucaja_u_oceni', 'otkucaja_klase_N', 'Se_proc', 'PP_proc', 'FN', 'FP'});
T1 = [T1; {"ukupno / prosek", sum(R.TP + R.FN), sum(R.n_N), ...
    round(mean(R.Se), 2), round(mean(R.PP), 2), sum(R.FN), sum(R.FP)}];
writetable(T1, xlsx, 'Sheet', 'T1_zapisi');
fprintf('\n=== T1: zapisi i tacnost detektora na cistom signalu (5-295 s) ===\n');
disp(T1)

for i = 1:4
    mm = [bez metode_sum{i}];
    red = cell(numel(mm), 8);
    for k = 1:numel(mm)
        p = @(kol) prosek(T, sumovi(i), mm(k), 6, kol);
        red(k, :) = {mm(k), round(p("SNR_imp"), 2), round(p("PRD"), 1), round(p("absST_J"), 1), ...
            round(p("p25_J"), 1), round(p("p100_J"), 1), round(p("dR_sr"), 1), round(p("pR"), 1)};
    end
    Ti = cell2table(red, 'VariableNames', {'metoda', 'SNR_imp_dB', 'PRD_proc', ...
        'ST_J_uV', 'ST_J_preko25_proc', 'ST_J_preko100_proc', 'R_promena_proc', 'R_van_IEC_proc'});
    writetable(Ti, xlsx, 'Sheet', sprintf('T%d_%s', i+1, sumovi(i)));
    fprintf('\n=== T%d: %s, SNR = 6 dB (prosek 17 zapisa) ===\n', i+1, naziv_sum(i));
    disp(Ti)
end

red = {};
for i = 1:4
    for m = [bez metode_sum{i}]
        u = T.sum == sumovi(i) & T.metoda == m & T.SNR_zadat == 0;
        red(end+1, :) = {sumovi(i), m, round(prosek(T, sumovi(i), m, 0, "Se"), 2), ...
            round(prosek(T, sumovi(i), m, 0, "PP"), 2), sum(T.FN(u)), sum(T.FP(u))};
    end
end
T6 = cell2table(red, 'VariableNames', {'sum', 'metoda', 'Se_proc', 'PP_proc', 'FN_ukupno', 'FP_ukupno'});
writetable(T6, xlsx, 'Sheet', 'T6_detekcija_0dB');
fprintf('\n=== T6: detekcija na 0 dB (Se, +P: prosek zapisa; FN, FP: zbir svih zapisa) ===\n');
disp(T6)

kolone = ["SNR_imp" "RMSE" "PRD" "r" "absST_J" "p25_J" "p100_J" ...
          "absST_J60" "p25_J60" "p100_J60" "dR_sr" "absR" "pR" "Se" "PP"];
red = {};
for i = 1:4
    for m = [bez metode_sum{i}]
        for snr = snr_lista
            v = arrayfun(@(kol) prosek(T, sumovi(i), m, snr, kol), kolone);
            red(end+1, :) = [{sumovi(i), m, snr}, num2cell(round(v, 3))];
        end
    end
end
P1 = cell2table(red, 'VariableNames', [{'sum', 'metoda', 'SNR_zadat'}, cellstr(kolone)]);
writetable(P1, xlsx, 'Sheet', 'P1_svi_SNR');
fprintf('\nP1: %d redova, svi SNR i sve mere -> %s\n', height(P1), xlsx);

fprintf('\n=== Provera J naspram J+60 (6 dB): metode poredjane od najmanje do najvece promene ST ===\n');
for i = 1:4
    mm  = metode_sum{i};
    sJ  = arrayfun(@(m) prosek(T, sumovi(i), m, 6, "absST_J"),   mm);
    s60 = arrayfun(@(m) prosek(T, sumovi(i), m, 6, "absST_J60"), mm);
    [~, iJ] = sort(sJ);  [~, i60] = sort(s60);
    fprintf('%-5s J:    %s\n', sumovi(i), strjoin(mm(iJ),  ' < '));
    fprintf('%-5s J+60: %s\n', '',        strjoin(mm(i60), ' < '));
end

naslovi = ["Poboljšanje SNR-a u zavisnosti od jačine šuma (prosek 17 zapisa)", ...
           "Promena ST nivoa u J tački u zavisnosti od jačine šuma (prosek 17 zapisa)"];
kol_sl  = ["SNR_imp" "absST_J"];
y_osa   = ["SNR_{imp} (dB)", "|\DeltaST(J)| (µV)"];
fajl    = ["rad_S1_snr_imp.png" "rad_S2_st_j.png"];
for s = 1:2
    f = figure('WindowStyle', 'docked');
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    for i = 1:4
        ax = nexttile(tl);  hold(ax, 'on')
        mm = metode_sum{i};
        if s == 2, mm = [bez mm]; end
        for m = mm
            y = arrayfun(@(snr) prosek(T, sumovi(i), m, snr, kol_sl(s)), snr_lista);
            [c, ls, mk] = stil(m);
            plot(ax, snr_lista, y, 'Color', c, 'LineStyle', ls, 'Marker', mk, ...
                'LineWidth', 1.5, 'DisplayName', m);
        end
        if s == 1
            yline(ax, 0, 'k:', 'HandleVisibility', 'off');
        else
            pragovi(ax)
        end
        hold(ax, 'off'), grid(ax, 'on')
        set(ax, 'XDir', 'reverse');  xticks(ax, [0 6 12 18]);  xlim(ax, [-1 19])
        xlabel(ax, 'Zadati SNR na ulazu (dB)   \rightarrow  jači šum')
        ylabel(ax, y_osa(s))
        title(ax, naziv_sum(i))
        legend(ax, 'Location', 'eastoutside')
    end
    title(tl, naslovi(s))
    zarez(f);
    exportgraphics(f, fullfile('rezultati', fajl(s)), 'Resolution', 600);
end

f = figure('WindowStyle', 'docked');
tl = tiledlayout(f, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for i = 1:4
    ax = nexttile(tl);  hold(ax, 'on')
    for m = [bez metode_sum{i}]
        x = prosek(T, sumovi(i), m, 6, "SNR_imp");
        y = prosek(T, sumovi(i), m, 6, "absST_J");
        [c, ~, mk] = stil(m);
        plot(ax, x, y, 'LineStyle', 'none', 'Marker', mk, 'MarkerSize', 10, ...
            'Color', c, 'MarkerFaceColor', c, 'DisplayName', m);
    end
    pragovi(ax)
    hold(ax, 'off'), grid(ax, 'on')
    yl = ylim(ax);  ylim(ax, [0 max(yl(2), 110)])
    xl = xlim(ax);  xlim(ax, [xl(1) - 0.04*diff(xl), xl(2)])
    xlabel(ax, 'SNR_{imp} (dB)   \rightarrow  više uklonjenog šuma')
    ylabel(ax, '|\DeltaST(J)| (µV)   \uparrow  veća promena ST')
    title(ax, naziv_sum(i))
    legend(ax, 'Location', 'eastoutside')
end
title(tl, {'Uklanjanje šuma naspram promene ST nivoa, SNR = 6 dB (prosek 17 zapisa)', ...
    'Bolje je desno (više uklonjenog šuma) i dole (manja promena ST)'})
zarez(f);
exportgraphics(f, fullfile('rezultati', 'rad_S3_ciscenje_izoblicenje.png'), 'Resolution', 600);

disp('Gotovo: rad_tabele.xlsx i slike rad_S1-S3 su u folderu rezultati')

function pragovi(ax)
    yline(ax, 25,  '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1, 'DisplayName', 'prag 25 µV (IEC)');
    yline(ax, 100, '-.', 'Color', [0.4 0.4 0.4], 'LineWidth', 1, 'DisplayName', 'prag 100 µV (klinički)');
end

function v = prosek(T, s, m, snr, kol)
    u = T.sum == s & T.metoda == m & T.SNR_zadat == snr;
    assert(sum(u) == 17, 'Za %s, %s, %d dB ima %d redova umesto 17', s, m, snr, sum(u));
    v = mean(T.(char(kol))(u));
end

function [c, ls, mk] = stil(m)
    switch m
        case "bez filtriranja", c = [0.5 0.5 0.5];  ls = ':';  mk = 'x';
        case "BW1", c = [1 0 0];        ls = '-';  mk = 'o';
        case "BW2", c = [0 0 1];        ls = '-';  mk = 'o';
        case "BW3", c = [1 0 1];        ls = '-';  mk = 'o';
        case "BW4", c = [0 0.6 0];      ls = '-';  mk = 'o';
        case "BW5", c = [0 0.7 0.7];    ls = '-';  mk = 'o';
        case "MA1", c = [0 0 1];        ls = '--'; mk = 's';
        case "MA2", c = [0.6 0 0.6];    ls = '--'; mk = 's';
        case "MA3", c = [0 0.6 0.3];    ls = '--'; mk = 's';
        case "MA4", c = [0.8 0 0.2];    ls = '--'; mk = 's';
        case "PL1", c = [0 0 1];        ls = '-';  mk = '^';
        case "PL2", c = [1 0 1];        ls = '-';  mk = '^';
        case "PL3", c = [0.85 0.4 0];   ls = '-';  mk = '^';
    end
end
