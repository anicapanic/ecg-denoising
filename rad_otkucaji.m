% RAD_OTKUCAJI  Primer otkucaja za svaku vrstu suma (Slike 6.1-6.4).
addpath('src')

lastwarn('');
filtri_pl1(zeros(1000, 1), 360);
[~, idUpoz] = lastwarn;
if ~isempty(idUpoz), warning('off', idUpoz); end

z = 100;  trajanje = 300;  snr = 6;  ivica = 5;
sumovi     = ["bw" "ma" "em" "50hz"];
naziv_sum  = ["drift bazne linije (bw)" "mišićni šum (ma)" ...
              "pomeranje elektroda (em)" "mrežna smetnja 50 Hz"];
metode_sum = {["BW1" "BW2" "BW3" "BW4" "BW5"], ["MA1" "MA2" "MA3" "MA4"], ...
              ["BW1" "BW2" "BW3" "BW4" "BW5" "MA1" "MA2" "MA3" "MA4"], ...
              ["PL1" "PL2" "PL3"]};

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

dOn = round(Tz(1,3) * fs / 1000);
dJ  = round(Tz(1,4) * fs / 1000);
d60 = dJ + round(0.060 * fs);
t_on = dOn/fs*1000;  t_J = dJ/fs*1000;  t_60 = d60/fs*1000;

pre_ = round(0.3*fs);  posle_ = round(0.6*fs);
Rn = idx(kN);
Rn = Rn(Rn/fs > ivica & Rn/fs < trajanje - ivica & Rn - pre_ >= 1 & Rn + posle_ <= N);

S = load(fullfile('rezultati', 'eksperiment.mat'), 'T');
T = S.T;

for i = 1:4
    s = sumovi(i);
    mm = metode_sum{i};
    st = zeros(size(mm));
    for k = 1:numel(mm)
        uu = T.sum == s & T.metoda == mm(k) & T.SNR_zadat == snr;
        st(k) = mean(T.absST_J(uu));
    end
    [~, ib] = min(st);  [~, iw] = max(st);
    mb = mm(ib);  mw = mm(iw);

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
    [y, w_skal] = dodaj_sum(x_ref, w, snr);
    yb = primeni(mb, y, fs);
    yw = primeni(mw, y, fs);

    P_ok = zeros(numel(Rn), 1);
    for j = 1:numel(Rn)
        P_ok(j) = mean(w_skal(Rn(j) - pre_ : Rn(j) + posle_).^2);
    end
    [~, jm] = min(P_ok);  [~, jb] = max(P_ok);
    izbor  = Rn([jm jb]);
    opis_o = ["najmanje", "najviše"];

    f = figure('WindowStyle', 'docked');
    ax = gobjects(2, 2);
    for m = 1:2
        R  = izbor(m);
        os = R - pre_ : R + posle_;
        t_ms = (os - R) / fs * 1000;
        dST = @(v) 1000 * ((v(R+dJ) - v(R+dOn)) - (x_ref(R+dJ) - x_ref(R+dOn)));

        ax(1,m) = subplot(2, 2, m);
        plot(t_ms, y(os), 'Color', [0.85 0.4 0]), hold on
        plot(t_ms, x_ref(os), 'k', 'LineWidth', 2)
        tacke(t_on, t_J, t_60)
        hold off, grid on
        ylabel('Amplituda (mV)')
        title(sprintf('Otkucaj sa %s šuma (%.1f s)', opis_o(m), R/fs))

        ax(2,m) = subplot(2, 2, 2+m);
        [cb, lb] = stil(mb);  [cw, lw] = stil(mw);
        plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
        plot(t_ms, yb(os), 'Color', cb, 'LineStyle', lb, 'LineWidth', 1.3)
        plot(t_ms, yw(os), 'Color', cw, 'LineStyle', lw, 'LineWidth', 1.3)
        tacke(t_on, t_J, t_60)
        hold off, grid on
        xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
        title(sprintf('Izlazi metoda: \\DeltaST(J) %s %.0f µV, %s %.0f µV', ...
            mb, dST(yb), mw, dST(yw)))
        fprintf('%-5s otkucaj sa %s suma na %6.2f s: dST(J) %s = %6.1f uV, %s = %6.1f uV\n', ...
            s, opis_o(m), R/fs, mb, dST(yb), mw, dST(yw));
    end
    linkaxes(ax(:), 'y')
    legend(ax(1,2), 'signal sa šumom', 'referenca', 'početak QRS-a', 'J', 'J + 60 ms', ...
        'Location', 'best')
    legend(ax(2,2), 'referenca', "najmanja promena ST: " + mb, ...
        "najveća promena ST: " + mw, 'Location', 'best')
    sgtitle(sprintf('Zapis %d, %s, SNR = %d dB', z, naziv_sum(i), snr))
    zarez(f);
    exportgraphics(f, fullfile('rezultati', sprintf('rad_S%d_otkucaj_%s.png', i+3, s)), ...
        'Resolution', 600);
end
disp('Gotovo: slike rad_S4-S7 su u folderu rezultati')

function tacke(t_on, t_J, t_60)
    xline(t_on, 'g', 'LineWidth', 1.5)
    xline(t_J,  'm', 'LineWidth', 1.5)
    xline(t_60, 'm--', 'LineWidth', 1.5)
end

function yf = primeni(m, y, fs)
    switch m
        case "BW1", yf = filtri_bw1(y, fs);
        case "BW2", yf = filtri_bw2(y, fs);
        case "BW3", yf = filtri_bw3(y, fs);
        case "BW4", yf = filtri_bw4(y, fs);
        case "BW5", yf = filtri_bw5(y, fs);
        case "MA1", yf = filtri_ma1(y, fs);
        case "MA2", yf = filtri_ma2(y, fs);
        case "MA3", yf = filtri_ma3(y);
        case "MA4", yf = filtri_ma4(y);
        case "PL1", yf = filtri_pl1(y, fs);
        case "PL2", yf = filtri_pl2(y, fs);
        case "PL3", yf = filtri_pl3(y, fs);
    end
    yf = yf(:);
end

function [c, ls] = stil(m)
    switch m
        case "BW1", c = [1 0 0];        ls = '-';
        case "BW2", c = [0 0 1];        ls = '-';
        case "BW3", c = [1 0 1];        ls = '-';
        case "BW4", c = [0 0.6 0];      ls = '-';
        case "BW5", c = [0 0.7 0.7];    ls = '-';
        case "MA1", c = [0 0 1];        ls = '--';
        case "MA2", c = [0.6 0 0.6];    ls = '--';
        case "MA3", c = [0 0.6 0.3];    ls = '--';
        case "MA4", c = [0.8 0 0.2];    ls = '--';
        case "PL1", c = [0 0 1];        ls = '-';
        case "PL2", c = [1 0 1];        ls = '-';
        case "PL3", c = [0.85 0.4 0];   ls = '-';
    end
end
