% TEST_MA4  Metoda MA4 u poredjenju sa MA1.
addpath('src')

trajanje = 60;
[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', trajanje);
x = sig(:, strcmp(opis, 'MLII'));
[idx, tip, jeOtk] = ucitaj_anotacije('data/mitdb/100');
uzmi = jeOtk & idx <= numel(x);
R    = idx(uzmi);
tipR = tip(uzmi);
x_ref = ukloni_baznu_liniju(x, R, fs);

w = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
w = w(:,1);
w_bez = filtri_bw3(w, fs);
iv = round(5*fs) + (1:numel(x_ref))';
w_bez = w_bez(iv);
[y, w_skal] = dodaj_sum(x_ref, w_bez, 6);

nivo = 4;  talasic = 'sym5';
Y1 = filtri_ma1(y, fs, 40);
[Y4, kP, kU] = filtri_ma4(y, nivo, talasic);

fprintf('MA4: %s, %d nivoa; aproksimacija 0-%.1f Hz ostaje netaknuta\n', ...
    talasic, nivo, fs/2^(nivo+1));
prag = nan(1, nivo);
for j = 1:nivo
    pre_j = kU{j};  pos_j = kP{j};
    nz = pos_j ~= 0;
    if any(nz)
        prag(j) = median(abs(pre_j(nz)) - abs(pos_j(nz)));
    end
    fprintf('  nivo %d (%5.1f-%5.1f Hz): prag %.4f | postavljeno na nulu %5.1f %% koeficijenata\n', ...
        j, fs/2^(j+1), fs/2^j, prag(j), 100*mean(~nz));
end

c1 = 'b';  c4 = [0.8 0 0.2];

[Cr, Lr] = wavedec(x_ref, nivo, talasic);
figA = figure;
nivoi_prikaz = [3 4];
axA = gobjects(1, 2);
for m = 1:2
    j  = nivoi_prikaz(m);
    cu = kU{j};  cr = detcoef(Cr, Lr, j);
    tu = linspace(0, trajanje, numel(cu));  tr = linspace(0, trajanje, numel(cr));
    axA(m) = subplot(2,1,m);
    plot(tu, cu, 'Color', [0.85 0.4 0]), hold on
    plot(tr, cr, 'k', 'LineWidth', 1.2)
    yline([prag(j) -prag(j)], '--', 'Color', c4, 'LineWidth', 1.2)
    hold off, grid on
    ylabel('Koeficijent (mV)')
    title(sprintf('Nivo %d (%.1f-%.1f Hz): koeficijenti ulaza i čistog EKG-a; isprekidano: prag ±%.3f', ...
        j, fs/2^(j+1), fs/2^j, prag(j)))
end
linkaxes(axA, 'x'), xlim([5 55])
xlabel(axA(2), 'Vreme (s)')
legend(axA(1), 'ulaz (EKG + šum)', 'čist EKG (referenca)', 'prag', 'Location', 'best')

pre_   = round(0.3*fs);  posle_ = round(0.6*fs);
kand   = find(tipR == 1 & R/fs > 5 & R/fs < 55);
P_ok   = zeros(numel(kand), 1);
for j = 1:numel(kand)
    P_ok(j) = mean(w_skal(R(kand(j)) - pre_ : R(kand(j)) + posle_).^2);
end
[~, jm] = min(P_ok);  [~, jb] = max(P_ok);
izbor  = [kand(jm), kand(jb)];
opis_o = {'Najmirniji', 'Najbučniji'};
fprintf('Otkucaji za prikaz: najmirniji na %.2f s, najbucniji na %.2f s\n', ...
    R(izbor(1))/fs, R(izbor(2))/fs);

figB = figure;
axB = gobjects(2,2);
for m = 1:2
    k  = izbor(m);
    os = R(k) - pre_ : R(k) + posle_;
    t_ms = (os - R(k)) / fs * 1000;
    axB(1,m) = subplot(2,2,m);
    plot(t_ms, y(os), 'Color', [0.85 0.4 0]), hold on
    plot(t_ms, x_ref(os), 'k', 'LineWidth', 2)
    xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
    hold off, grid on
    ylabel('Amplituda (mV)')
    title(sprintf('%s otkucaj (%.1f s; šum %.3f mV ef.): ULAZ', opis_o{m}, R(k)/fs, ...
        sqrt(mean(w_skal(os).^2))))
    axB(2,m) = subplot(2,2,2+m);
    plot(t_ms, x_ref(os), 'k', 'LineWidth', 2), hold on
    plot(t_ms, Y1(os), 'Color', c1, 'LineWidth', 1.1)
    plot(t_ms, Y4(os), 'Color', c4, 'LineWidth', 1.1)
    xline(30, ':', 'J'), xline(90, ':', 'J + 60 ms')
    hold off, grid on
    xlabel('Vreme u odnosu na R zubac (ms)'), ylabel('Amplituda (mV)')
    title('POSLE MA1 (40 Hz) i MA4 (wavelet)')
end
linkaxes(axB(:), 'y')
legend(axB(1,2), 'ulaz (sa šumom)', 'referenca', 'Location', 'best')
legend(axB(2,2), 'referenca', 'MA1 (Butterworth, 40 Hz)', 'MA4 (wavelet)', 'Location', 'best')

prikaz = tm >= 5 & tm <= 55;
figC = figure;
axC(1) = subplot(2,1,1);
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
plot(tm(prikaz), Y1(prikaz) - x_ref(prikaz), 'Color', c1), hold off, grid on
ylabel('Greška (mV)'), title('Greška posle MA1, fc = 40 Hz (siva: dodati šum)')
axC(2) = subplot(2,1,2);
plot(tm(prikaz), y(prikaz) - x_ref(prikaz), 'Color', [0.75 0.75 0.75]), hold on
plot(tm(prikaz), Y4(prikaz) - x_ref(prikaz), 'Color', c4), hold off, grid on
ylabel('Greška (mV)'), title('Greška posle MA4, wavelet (siva: dodati šum)')
linkaxes(axC, 'xy')
xlabel(axC(2), 'Vreme (s)')

sred = tm > 5 & tm < trajanje - 5;
rmse = @(s) sqrt(mean((s(sred) - x_ref(sred)).^2));
ws = w_skal(sred);
f_apr = fs/2^(nivo+1);
fprintf('Udeo snage suma ispod %.1f Hz (u aproksimaciji, MA4 ga ne dira): %.1f %%\n', ...
    f_apr, 100 * snaga(ws, fs, 0, f_apr) / snaga(ws, fs, 0, Inf));
fprintf('RMSE pre filtriranja: %.4f mV | MA1 (40 Hz) = %.4f mV | MA4 = %.4f mV\n', ...
    rmse(y), rmse(Y1), rmse(Y4));
k  = izbor(1);  os = R(k) - 10 : R(k) + 10;
fprintf('Vrh R na najmirnijem otkucaju: referenca %.3f mV | MA1 (40 Hz) %.3f mV | MA4 %.3f mV\n', ...
    max(x_ref(os)), max(Y1(os)), max(Y4(os)));

exportgraphics(figA, 'rezultati/ma4_koeficijenti.png', 'Resolution', 300);
exportgraphics(figB, 'rezultati/ma4_otkucaji.png', 'Resolution', 300);
exportgraphics(figC, 'rezultati/ma4_greska.png', 'Resolution', 300);

function P = snaga(s, fs, f1, f2)
    s  = s(:);  N = numel(s);
    X2 = abs(fft(s)).^2 / N^2;
    f  = (0:N-1)' * fs / N;
    f  = min(f, fs - f);
    P  = sum(X2(f >= f1 & f < f2));
end
