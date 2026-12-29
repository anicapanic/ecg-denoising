% RAD_SLIKE_METODE  Slike poglavlja 3 i 4: spektri, odzivi metoda i detektor otkucaja.
addpath('src')

lastwarn('');
filtri_pl1(zeros(1000, 1), 360);
[~, idUpoz] = lastwarn;
if ~isempty(idUpoz), warning('off', idUpoz); end

z = 100;  trajanje = 300;  snr = 6;

ime = sprintf('data/mitdb/%d', z);
[sig, fs, tm, opis] = ucitaj_ekg(ime, trajanje);
x = sig(:, strcmp(opis, 'MLII'));
N = numel(x);
[idx, tip, jeOtk] = ucitaj_anotacije(ime);
u = idx <= N;  idx = idx(u);  tip = tip(u);  jeOtk = jeOtk(u);
Rann = idx(jeOtk);
Tz = st_tacke();  Tz = Tz(Tz(:,1) == z, :);
kN = ismember(tip, Tz(:,2));
[~, red] = ismember(tip(kN), Tz(:,2));
x_ref = ukloni_baznu_liniju(x, idx(kN), fs, Tz(red, 3) - 20);

w_bw = ucitaj_ekg('data/nstdb/bw', trajanje);  w_bw = w_bw(1:N, 1);
w_em = ucitaj_ekg('data/nstdb/em', trajanje);  w_em = w_em(1:N, 1);
w_ma = ucitaj_ekg('data/nstdb/ma', trajanje + 10);
w_ma = filtri_bw3(w_ma(:,1), fs);
w_ma = w_ma(round(5*fs) + (1:N)');
w_pl = generisi_50hz(N, fs);

[y_bw, wsk_bw] = dodaj_sum(x_ref, w_bw, snr);
[y_ma, wsk_ma] = dodaj_sum(x_ref, w_ma, snr);
[y_pl, wsk_pl] = dodaj_sum(x_ref, w_pl, snr);

L = 8*fs;  prozor = hamming(L);  preklop = L/2;
[Px, f] = pwelch(x_ref - mean(x_ref), prozor, preklop, [], fs);
W = {w_bw, w_ma, w_em, w_pl};
imena = {'drift (bw)', 'mišićni šum (ma, bez drifta)', 'pomeranje elektroda (em)', ...
         'mrežna smetnja 50 Hz'};
P = zeros(numel(f), 4);
for k = 1:4
    [~, ws] = dodaj_sum(x_ref, W{k}, 0);
    P(:,k) = pwelch(ws, prozor, preklop, [], fs);
end
fg = figure('WindowStyle', 'docked');
opsezi  = {[0 180], [0 5]};
naslovi = {'Ceo opseg (0-180 Hz)', 'Niske frekvencije (0-5 Hz)'};
for p = 1:2
    subplot(2,1,p)
    plot(f, 10*log10(Px), 'k', 'LineWidth', 1.5), hold on
    plot(f, 10*log10(P))
    hold off, xlim(opsezi{p}), grid on
    xlabel('Frekvencija (Hz)'), ylabel('PSD (dB/Hz)')
    title(naslovi{p})
    legend([{'EKG (referenca, zapis 100)'}, imena], 'Location', 'eastoutside')
end
sgtitle('Spektralna gustina snage EKG-a i šumova iste snage kao EKG (SNR = 0 dB)')
sacuvaj(fg, 'rad_psd_ekg_sumovi')

[~, b1, a1] = filtri_bw1(y_bw, fs);
[H, f] = freqz(b1, a1, 2^16, fs);
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
plot(f, abs(H), 'r', f, abs(H).^2, 'b', 'LineWidth', 1.5)
xline(0.5, 'k--'), yline(1/sqrt(2), ':'), yline(0.5, ':')
xlim([0 3]), grid on
ylabel('|H(f)|'), title('Amplitudski odziv (fc = 0,5 Hz, red 2)')
legend('BW1: jedan prolaz |H|', 'BW2: filtfilt |H|^2', 'Location', 'southeast')
subplot(2,1,2)
plot(f, angle(H)*180/pi, 'r', f, zeros(size(f)), 'b', 'LineWidth', 1.5)
xlim([0 3]), grid on
xlabel('Frekvencija (Hz)'), ylabel('Faza (stepeni)')
title('Fazni odziv')
legend('BW1', 'BW2 (nulta faza)')
sacuvaj(fg, 'rad_bw12_odziv')

fc = 0.67;
[~, b3]      = filtri_bw3(y_bw, fs, fc);
[~, b2, a2]  = filtri_bw2(y_bw, fs, fc);
[~, b1, a1]  = filtri_bw1(y_bw, fs, fc);
[H3, f]   = freqz(b3, 1, 2^16, fs);
H2        = freqz(b2, a2, 2^16, fs);
[gd3, fgd] = grpdelay(b3, 1, 2^16, fs);
gd1        = grpdelay(b1, a1, 2^16, fs);
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
plot(f, abs(H3), 'm', f, abs(H2).^2, 'b', 'LineWidth', 1.5)
xline(fc, 'k--'), yline(0.5, ':')
xlim([0 3]), grid on
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|')
title('Amplitudski odziv, fc = 0,67 Hz')
legend('BW3: FIR, red 3000', 'Butterworth red 2, unapred-unazad, 0,67 Hz', 'Location', 'southeast')
subplot(2,1,2)
plot(fgd, gd3/fs, 'm', fgd, gd1/fs, 'r', 'LineWidth', 1.5)
xlim([0 20]), grid on
xlabel('Frekvencija (Hz)'), ylabel('Grupno kašnjenje (s)')
title('Grupno kašnjenje: FIR (pre nadoknade) i IIR u jednom prolazu')
legend('BW3: FIR', 'Butterworth red 2, jedan prolaz, 0,67 Hz', 'Location', 'east')
sacuvaj(fg, 'rad_bw3_odziv')

[~, baza4, med1] = filtri_bw4(y_bw, fs);
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
p1 = tm >= 20 & tm <= 24;
plot(tm(p1), y_bw(p1), 'Color', [0.6 0.6 0.6]), hold on
plot(tm(p1), med1(p1), 'g', 'LineWidth', 1.5)
plot(tm(p1), baza4(p1), 'r', 'LineWidth', 2)
hold off, grid on
ylabel('Amplituda (mV)')
title('Zasumljen signal, posle 1. medijana (200 ms) i posle 2. medijana (600 ms)')
legend('zasumljen signal', 'posle 1. medijana', 'procena bazne linije', 'Location', 'best')
subplot(2,1,2)
p2 = tm >= 5 & tm <= 55;
plot(tm(p2), wsk_bw(p2), 'k', 'LineWidth', 1.5), hold on
plot(tm(p2), baza4(p2), 'r')
hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Stvarno dodat drift i procena bazne linije (BW4)')
legend('dodati drift', 'procena BW4', 'Location', 'best')
sacuvaj(fg, 'rad_bw4_postupak')

[~, baza5, nivo5] = filtri_bw5(y_bw, fs);
fg = figure('WindowStyle', 'docked');
plot(tm(p2), wsk_bw(p2), 'k', 'LineWidth', 1.5), hold on
plot(tm(p2), baza5(p2), 'r')
hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title(sprintf('Stvarno dodat drift i procena bazne linije (BW5, aproksimacija nivoa %d)', nivo5))
legend('dodati drift', 'procena BW5', 'Location', 'best')
sacuvaj(fg, 'rad_bw5_procena')

fcs  = [25 40 100];
boje = {'r', 'b', [0 0.6 0]};
B = cell(1,3);  A = cell(1,3);
for i = 1:3
    [~, B{i}, A{i}] = filtri_ma1(y_ma, fs, fcs(i));
end
[Px, f] = pwelch(x_ref - mean(x_ref), prozor, preklop, [], fs);
Pw      = pwelch(wsk_ma,              prozor, preklop, [], fs);
fg = figure('WindowStyle', 'docked');
ax = gobjects(1,2);
ax(1) = subplot(2,1,1);
plot(f, 10*log10(Px), 'k'), hold on
plot(f, 10*log10(Pw), 'Color', [0.85 0.4 0]), hold off, grid on
xline(fcs, ':')
ylabel('PSD (dB/Hz)')
title('Spektralna gustina snage: referentni EKG i mišićni šum bez drifta (SNR = 6 dB)')
legend('EKG (referenca)', 'mišićni šum (ma, bez drifta)', 'Location', 'northeast')
ax(2) = subplot(2,1,2);
for i = 1:3
    [H, fh] = freqz(B{i}, A{i}, 2^14, fs);
    plot(fh, abs(H).^2, 'Color', boje{i}, 'LineWidth', 1.5), hold on
end
yline(0.5, ':'), hold off, grid on
ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|^2')
title('Odziv MA1 (Butterworth NF, red 2, filtfilt: |H|^2)')
legend('fc = 25 Hz', 'fc = 40 Hz', 'fc = 100 Hz', 'Location', 'northeast')
linkaxes(ax, 'x'), xlim(ax(1), [0 180])
sacuvaj(fg, 'rad_ma1_spektar_odziv')

c1 = 'b';  c2 = [0.6 0 0.6];
[~, b1, a1] = filtri_ma1(y_ma, fs, 40);
[~, b2]     = filtri_ma2(y_ma, fs, 40);
[H1, f] = freqz(b1, a1, 2^14, fs);
H2      = freqz(b2, 1,  2^14, fs);
fg = figure('WindowStyle', 'docked');
subplot(3,1,1)
plot(f, abs(H1).^2, 'Color', c1, 'LineWidth', 1.5), hold on
plot(f, abs(H2), 'Color', c2, 'LineWidth', 1.5)
xline(40, ':'), yline(0.5, ':'), hold off, grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Odziv, fc = 40 Hz: MA1 (|H|^2, filtfilt) i MA2 (|H|, FIR red 1000)')
legend('MA1: Butterworth, postepena ivica', 'MA2: FIR, oštra ivica', 'Location', 'northeast')
subplot(3,1,2)
plot(f, abs(H1).^2, 'Color', c1, 'LineWidth', 1.5), hold on
plot(f, abs(H2), 'Color', c2, 'LineWidth', 1.5)
xline(40, ':'), yline(0.5, ':'), hold off, grid on
xlim([34 46]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Uvećano oko 40 Hz: obe krive prolaze kroz 0,5 na 40 Hz')
subplot(3,1,3)
K  = round(0.1*fs);
d  = zeros(2*K+1, 1);  d(K+1) = 1;
h1 = filtfilt(b1, a1, d);
D2 = (numel(b2)-1)/2;
h2 = b2(D2+1-K : D2+1+K);
t_h = (-K:K)' / fs * 1000;
plot(t_h, h1, 'Color', c1, 'LineWidth', 1.5), hold on
plot(t_h, h2, 'Color', c2, 'LineWidth', 1.5), hold off, grid on
xlabel('Vreme (ms)'), ylabel('Impulsni odziv h[n]')
title('Impulsni odziv (centriran): oštra ivica u frekvenciji = duge oscilacije u vremenu')
legend('MA1', 'MA2', 'Location', 'northeast')
sacuvaj(fg, 'rad_ma2_odziv')

c3 = [0 0.6 0.3];  redSG = 4;  duz = 17;
Bsg = sgolay(redSG, duz);
h3  = Bsg((duz+1)/2, :);
[H1, f] = freqz(b1, a1, 2^14, fs);
H3      = freqz(h3, 1,  2^14, fs);
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
plot(f, abs(H1).^2, 'Color', c1, 'LineWidth', 1.5), hold on
plot(f, abs(H3), 'Color', c3, 'LineWidth', 1.5)
yline(0.5, ':'), hold off, grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title(sprintf('Odziv: MA1 (|H|^2, filtfilt, 40 Hz) i MA3 (Savitzky-Golay, red %d, prozor %d odbiraka)', ...
    redSG, duz))
legend('MA1: Butterworth', 'MA3: Savitzky-Golay', 'Location', 'northeast')
subplot(2,1,2)
h3c = zeros(2*K+1, 1);
M3  = (duz-1)/2;
h3c(K+1-M3 : K+1+M3) = h3;
plot(t_h, h1, 'Color', c1, 'LineWidth', 1.5), hold on
stem(t_h, h3c, 'Color', c3, 'LineWidth', 1.2, 'Marker', '.'), hold off, grid on
xlim([-50 50])
xlabel('Vreme (ms)'), ylabel('Impulsni odziv h[n]')
title(sprintf('Impulsni odziv (centriran): MA3 ima samo %d koeficijenata', duz))
legend('MA1', 'MA3', 'Location', 'northeast')
sacuvaj(fg, 'rad_ma3_odziv')

nivo = 4;  talasic = 'sym5';  c4 = [0.8 0 0.2];
[~, kP, kU] = filtri_ma4(y_ma, nivo, talasic);
prag = nan(1, nivo);
for j = 1:nivo
    nz = kP{j} ~= 0;
    if any(nz), prag(j) = median(abs(kU{j}(nz)) - abs(kP{j}(nz))); end
end
[Cr, Lr] = wavedec(x_ref, nivo, talasic);
fg = figure('WindowStyle', 'docked');
nivoi_prikaz = [3 4];
ax = gobjects(1, 2);
for m = 1:2
    j  = nivoi_prikaz(m);
    cu = kU{j};  cr = detcoef(Cr, Lr, j);
    tu = linspace(0, trajanje, numel(cu));  tr = linspace(0, trajanje, numel(cr));
    ax(m) = subplot(2,1,m);
    plot(tu, cu, 'Color', [0.85 0.4 0]), hold on
    plot(tr, cr, 'k', 'LineWidth', 1.2)
    yline([prag(j) -prag(j)], '--', 'Color', c4, 'LineWidth', 1.2)
    hold off, grid on
    ylabel('Koeficijent (mV)')
    title(sprintf('Nivo %d (%.1f-%.1f Hz): koeficijenti ulaza i čistog EKG-a; isprekidano: prag ±%.3f', ...
        j, fs/2^(j+1), fs/2^j, prag(j)))
end
linkaxes(ax, 'x'), xlim(ax(1), [5 55])
xlabel(ax(2), 'Vreme (s)')
legend(ax(1), 'ulaz (EKG + šum)', 'čist EKG (referenca)', 'prag', 'Location', 'best')
sacuvaj(fg, 'rad_ma4_koeficijenti')

Qs   = [10 30 50];
boje = {'r', 'b', [0 0.6 0]};
B = cell(1,3);  A = cell(1,3);
for i = 1:3
    [~, B{i}, A{i}] = filtri_pl1(y_pl, fs, Qs(i));
end
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
[H, f] = freqz(B{2}, A{2}, 2^16, fs);
plot(f, abs(H).^2, 'b', 'LineWidth', 1.2), grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|^2')
title('Ceo lanac notch filtara, Q = 30: nepropusni opsezi na 50, 100 i 150 Hz')
subplot(2,1,2)
for i = 1:3
    [H, f] = freqz(B{i}, A{i}, 2^16, fs);
    plot(f, abs(H).^2, 'Color', boje{i}, 'LineWidth', 1.5), hold on
end
xregion(49.8, 50.2)
hold off, grid on
xlim([46 54]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('|H(f)|^2')
title('Nepropusni opseg oko 50 Hz za tri vrednosti Q (osenčeno: 49,8-50,2 Hz)')
legend('Q = 10 (širina 5 Hz)', 'Q = 30 (1,7 Hz)', 'Q = 50 (1 Hz)', 'Location', 'southeast')
sacuvaj(fg, 'rad_pl1_odziv')

[~, b2]     = filtri_pl2(y_pl, fs);
[~, b1, a1] = filtri_pl1(y_pl, fs, 10);
[H2, f] = freqz(b2, 1, 2^16, fs);
H1      = freqz(b1, a1, 2^16, fs);
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
plot(f, abs(H2), 'm', f, abs(H1).^2, 'b', 'LineWidth', 1.2), grid on
xlim([0 180]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Ceo opseg: PL2 (FIR) i PL1 (notch, Q = 10)')
legend('PL2: FIR, |H|', 'PL1: notch, |H|^2', 'Location', 'southwest')
subplot(2,1,2)
plot(f, abs(H2), 'm', f, abs(H1).^2, 'b', 'LineWidth', 1.5), hold on
xregion(49.8, 50.2)
hold off, grid on
xlim([44 56]), ylim([0 1.1])
xlabel('Frekvencija (Hz)'), ylabel('Pojačanje (bez jedinice)')
title('Oko 50 Hz (osenčeno: 49,8-50,2 Hz)')
legend('PL2: FIR 48-52 Hz', 'PL1: notch, Q = 10', 'Location', 'southeast')
sacuvaj(fg, 'rad_pl2_odziv')

a = (w_pl - mean(w_pl)) \ wsk_pl;
amp_prava = a * (1 + 0.1*sin(2*pi*0.1*tm));
Y3 = zeros(N, 3);  AMP = cell(1,3);
for i = 1:3
    [Y3(:,i), AMP{i}] = filtri_pl3(y_pl, fs, Qs(i));
end
fg = figure('WindowStyle', 'docked');
subplot(2,1,1)
prvih = tm <= 0.5;
plot(tm(prvih), wsk_pl(prvih), 'k', 'LineWidth', 1.5), hold on
plot(tm(prvih), y_pl(prvih) - Y3(prvih,2), 'b')
hold off, grid on
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Prvih 0,5 s: stvarna smetnja i procena LMS-a (Q = 30)')
legend('stvarna smetnja', 'procena LMS-a', 'Location', 'best')
subplot(2,1,2)
plot(tm, amp_prava, 'k', 'LineWidth', 2), hold on
for i = 1:3
    plot(tm, AMP{i}(:,1), 'Color', boje{i})
end
hold off, grid on
xlim([0 60])
xlabel('Vreme (s)'), ylabel('Amplituda (mV)')
title('Amplituda smetnje na 50 Hz: stvarna i naučena (prvih 60 s)')
legend('stvarna', 'LMS, Q = 10', 'LMS, Q = 30', 'LMS, Q = 50', 'Location', 'best')
sacuvaj(fg, 'rad_pl3_ucenje')

[Dref, Iref] = detekcija_r(x_ref, fs);
fg = figure('WindowStyle', 'docked');
p3 = tm >= 10 & tm <= 15;
ax = gobjects(1,3);
ax(1) = subplot(3,1,1);
plot(tm(p3), x_ref(p3), 'k'), hold on
an = Rann(Rann/fs >= 10 & Rann/fs <= 15);  dt = Dref(Dref/fs >= 10 & Dref/fs <= 15);
plot(an/fs, x_ref(an), 'bx', 'MarkerSize', 10, 'LineWidth', 1.5)
plot(dt/fs, x_ref(dt), 'ro', 'MarkerSize', 8, 'LineWidth', 1.2), hold off, grid on
ylabel('mV'), title('Referenca (čist EKG): anotacije (x) i detekcije (o)')
legend('EKG', 'anotacija', 'detekcija', 'Location', 'northeast')
ax(2) = subplot(3,1,2);
plot(tm(p3), Iref.xf(p3), 'k'), grid on
ylabel('mV'), title('Posle propusnika opsega 5-15 Hz')
ax(3) = subplot(3,1,3);
plot(tm(p3), Iref.mwi(p3), 'k'), hold on
up = Iref.lok/fs >= 10 & Iref.lok/fs <= 15;
stairs(Iref.lok(up)/fs, Iref.thr1(up), 'r--', 'LineWidth', 1.2), hold off, grid on
ylabel('(mV/s)^2'), xlabel('Vreme (s)')
title('Posle izvoda, kvadriranja i integratora (150 ms); isprekidano: prag THR1')
linkaxes(ax, 'x')
sacuvaj(fg, 'rad_detekcija_koraci')

disp('Gotovo: 13 slika rad_* za poglavlja 3 i 4 su u folderu rezultati')

function sacuvaj(fg, ime)
    zarez(fg);
    exportgraphics(fg, fullfile('rezultati', [ime '.png']), 'Resolution', 600);
end
