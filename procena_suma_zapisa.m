% PROCENA_SUMA_ZAPISA  Procena sopstvenog suma zapisa iz baze MIT-BIH (izbor zapisa).
addpath('src')

kandidati = [100 106 109 113 114 115 119 122 123 124 202 205 209 213 219 220 ...
    230 231 233 101 103 111 112 116 117 118 121 201 212 214 215 221 223 234];

M = numel(kandidati);
snr_vf  = zeros(M,1);
snr_bw  = zeros(M,1);
broj_tp = zeros(M,1);

for m = 1:M
    ime = num2str(kandidati(m));
    [sig, fs, ~, opis] = ucitaj_ekg(['data/mitdb/' ime], 1800);
    x = sig(:, strcmp(opis, 'MLII'));
    [idx, ~, jeOtk] = ucitaj_anotacije(['data/mitdb/' ime]);
    R = idx(jeOtk & idx <= numel(x));

    nivo = []; centar = []; ostatak = [];
    for i = 1:numel(R)-1
        RR = (R(i+1) - R(i)) / fs;
        if RR < 0.3 || RR > 2.5, continue, end
        pocetak = R(i)   + round((0.42*sqrt(RR) + 0.02) * fs);
        kraj    = R(i+1) - round(0.25 * fs);
        if kraj - pocetak < round(0.06*fs), continue, end
        w = x(pocetak:kraj);
        n = (0:numel(w)-1)';
        p = polyfit(n, w, 1);
        ostatak(end+1) = mean((w - polyval(p, n)).^2);
        nivo(end+1)    = mean(w);
        centar(end+1)  = (pocetak + kraj) / 2;
    end

    t = min(max((1:numel(x))', centar(1)), centar(end));
    baza = interp1(centar, nivo, t, 'spline');

    e  = x - baza;
    Ps = mean((e - mean(e)).^2);
    snr_vf(m)  = 10*log10(Ps / mean(ostatak));
    snr_bw(m)  = 10*log10(Ps / var(baza));
    broj_tp(m) = numel(ostatak);
    fprintf('%s gotov\n', ime);
end

T = table(kandidati', snr_vf, snr_bw, broj_tp, ...
    'VariableNames', {'zapis', 'snr_vf_dB', 'snr_bw_dB', 'broj_tp'});
T = sortrows(T, 'snr_vf_dB', 'descend');
disp(T)
writetable(T, 'rezultati/procena_suma_zapisa.csv');
