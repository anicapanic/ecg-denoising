% TEST_UCITAVANJE  Provera ucitavanja zapisa i anotacija.
addpath('src')

[sig, fs, tm, opis] = ucitaj_ekg('data/mitdb/100', 10);
[idx, ~, jeOtk] = ucitaj_anotacije('data/mitdb/100');
r = idx(jeOtk & idx <= numel(tm));

plot(tm, sig(:,1)), hold on
plot(tm(r), sig(r,1), 'ro')
xlabel('Vreme (s)'), ylabel('Amplituda (mV)'), title(opis{1})
