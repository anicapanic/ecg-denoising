% EKSPERIMENT  Zapisi x vrste suma x nivoi SNR x metode: mere kvaliteta, ST, R i detekcija.
addpath('src')

zapisi    = [100 103 109 113 114 116 119 122 124 205 212 214 219 221 223 233 234];

lastwarn('');
filtri_pl1(zeros(1000, 1), 360);
[~, idUpoz] = lastwarn;
if ~isempty(idUpoz), warning('off', idUpoz); end
trajanje  = 300;
snr_lista = [18 12 6 0];
ivica     = 5;
tol       = 0.150;

BW = {'BW1', @(y,fs) filtri_bw1(y, fs);  'BW2', @(y,fs) filtri_bw2(y, fs); ...
      'BW3', @(y,fs) filtri_bw3(y, fs);  'BW4', @(y,fs) filtri_bw4(y, fs); ...
      'BW5', @(y,fs) filtri_bw5(y, fs)};
MA = {'MA1', @(y,fs) filtri_ma1(y, fs);  'MA2', @(y,fs) filtri_ma2(y, fs); ...
      'MA3', @(y,fs) filtri_ma3(y);      'MA4', @(y,fs) filtri_ma4(y)};
PL = {'PL1', @(y,fs) filtri_pl1(y, fs);  'PL2', @(y,fs) filtri_pl2(y, fs); ...
      'PL3', @(y,fs) filtri_pl3(y, fs)};
sumovi  = {'bw', 'ma', 'em', '50hz'};
metode  = {BW, MA, [BW; MA], PL};

if numel(zapisi) == 1
    ime_fajla = fullfile('rezultati', 'eksperiment_probno');
else
    ime_fajla = fullfile('rezultati', 'eksperiment');
end

redovi = struct([]);
t_ukupno = tic;
for z = zapisi
    t_zapis = tic;
    ime = sprintf('data/mitdb/%d', z);
    [sig, fs, ~, opis] = ucitaj_ekg(ime, trajanje);
    x = sig(:, strcmp(opis, 'MLII'));
    N = numel(x);
    [idx, tip, jeOtk] = ucitaj_anotacije(ime);
    u = idx <= N;
    idx = idx(u);  tip = tip(u);  jeOtk = jeOtk(u);
    Rann  = idx(jeOtk);
    Tz = st_tacke();  Tz = Tz(Tz(:,1) == z, :);
    kN = ismember(tip, Tz(:,2));
    [~, red] = ismember(tip(kN), Tz(:,2));
    x_ref = ukloni_baznu_liniju(x, idx(kN), fs, Tz(red, 3) - 20);

    o = oceni_detekciju(detekcija_r(x_ref, fs), Rann, fs, tol, ivica, trajanje - ivica);
    s = st_nivo(x_ref, x_ref, idx, tip, fs, z, ivica);
    redovi = dodaj_red(redovi, z, 'nema', Inf, 'referenca', [], o, s);

    for i = 1:numel(sumovi)
        switch sumovi{i}
            case 'ma'
                w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
                w = filtri_bw3(w(:,1), fs);
                w = w(round(5*fs) + (1:N)');
            case '50hz'
                w = generisi_50hz(N, fs);
            otherwise
                w = ucitaj_ekg(['data/nstdb/' sumovi{i}], trajanje);
                w = w(1:N, 1);
        end
        M = metode{i};

        for snr = snr_lista
            y = dodaj_sum(x_ref, w, snr);
            imena  = [{'bez filtriranja'}; M(:,1)];
            izlazi = [{y}; cellfun(@(f) f(y, fs), M(:,2), 'UniformOutput', false)];
            for k = 1:numel(izlazi)
                yf = izlazi{k}(:);
                m = mere(x_ref, y, yf, fs, ivica);
                o = oceni_detekciju(detekcija_r(yf, fs), Rann, fs, tol, ivica, trajanje - ivica);
                s = st_nivo(x_ref, yf, idx, tip, fs, z, ivica);
                redovi = dodaj_red(redovi, z, sumovi{i}, snr, imena{k}, m, o, s);
            end
        end
    end

    T = struct2table(redovi);
    writetable(T, [ime_fajla '.csv']);
    save([ime_fajla '.mat'], 'T');
    fprintf('Zapis %d gotov za %.0f s (ukupno %.1f min)\n', z, toc(t_zapis), toc(t_ukupno)/60);
end
fprintf('Gotovo: %d redova u %s.csv\n', height(T), ime_fajla);

P = T(T.zapis == zapisi(1) & (T.SNR_zadat == 6 | isinf(T.SNR_zadat)), ...
      {'sum', 'metoda', 'SNR_ul', 'RMSE', 'SNR_imp', 'r', 'Se', 'PP', ...
       'absST_J', 'p100_J', 'absST_J60', 'p100_J60', 'dR_sr', 'pR'});
disp(P)

function redovi = dodaj_red(redovi, z, sumIme, snr, metoda, m, o, s)
    r.zapis     = z;
    r.sum       = string(sumIme);
    r.SNR_zadat = snr;
    r.metoda    = string(metoda);
    if isempty(m)
        r.SNR_ul = NaN;  r.RMSE = 0;  r.PRD = 0;  r.SNR_imp = NaN;  r.r = 1;
    else
        r.SNR_ul = m.SNR_ul;  r.RMSE = m.RMSE;  r.PRD = m.PRD;
        r.SNR_imp = m.SNR_imp;  r.r = m.r;
    end
    r.TP = o.TP;  r.FN = o.FN;  r.FP = o.FP;  r.Se = o.Se;  r.PP = o.PP;
    r.n_N       = s.n;
    r.absST_J   = s.absST_J;   r.p25_J   = s.p25_J;   r.p100_J   = s.p100_J;
    r.absST_J60 = s.absST_J60; r.p25_J60 = s.p25_J60; r.p100_J60 = s.p100_J60;
    r.dR_sr     = s.dR_sr;     r.absR    = s.absR;    r.pR       = s.pR;
    if isempty(redovi), redovi = r; else, redovi(end+1) = r; end
end
