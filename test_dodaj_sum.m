% TEST_DODAJ_SUM  Provera funkcije dodaj_sum.
addpath('src')
[x, fs] = ucitaj_ekg('data/mitdb/100', 10);
x = x(:,1);
w = generisi_50hz(numel(x), fs);

snr_lista = [24 18 12 6 0];
t = (0:numel(x)-1) / fs;

figure
for k = 1:numel(snr_lista)
    [y, ws] = dodaj_sum(x, w, snr_lista(k));
    snr_izm = 10*log10(sum((x - mean(x)).^2) / sum(ws.^2));
    fprintf('Zadato %2d dB, izmereno %.2f dB\n', snr_lista(k), snr_izm);

    subplot(numel(snr_lista), 1, k)
    plot(t, y), title(sprintf('SNR = %d dB', snr_lista(k)))
    ylim([-1 2])
end
xlabel('Vreme (s)')
