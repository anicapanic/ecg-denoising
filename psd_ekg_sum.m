% PSD_EKG_SUM  Spektralna gustina snage cistog EKG-a i cetiri vrste suma.
addpath('src')

trajanje = 300;
[x, fs] = ucitaj_ekg('data/mitdb/100', trajanje);
x = x(:,1);
x = x - mean(x);

imena  = {'bw', 'ma', 'em', '50 Hz'};
sumovi = cell(1, 4);
for k = 1:3
    w = ucitaj_ekg(['data/nstdb/' imena{k}], trajanje);
    sumovi{k} = w(:,1);
end
sumovi{4} = generisi_50hz(numel(x), fs);

L       = 8*fs;
prozor  = hamming(L);
preklop = L/2;

[Px, f] = pwelch(x, prozor, preklop, [], fs);
P = zeros(numel(f), 4);
for k = 1:4
    [~, ws] = dodaj_sum(x, sumovi{k}, 0);
    P(:,k) = pwelch(ws, prozor, preklop, [], fs);
end

opsezi  = {[0 180], [0 5]};
naslovi = {'Ceo opseg (0-180 Hz)', 'Niske frekvencije (0-5 Hz)'};
figure
for p = 1:2
    subplot(2,1,p)
    plot(f, 10*log10(Px), 'k', 'LineWidth', 1.5), hold on
    plot(f, 10*log10(P))
    hold off
    xlim(opsezi{p}), grid on
    xlabel('Frekvencija (Hz)'), ylabel('PSD (dB/Hz)')
    title(naslovi{p})
    legend(['EKG', imena], 'Location', 'best')
end
