function s = st_nivo(x_ref, yf, idx, tip, fs, zapis, ivica)
% ST_NIVO  Promena ST nivoa i amplitude R zupca u odnosu na referencu.

if nargin < 7 || isempty(ivica), ivica = 5; end
x_ref = x_ref(:);  yf = yf(:);  idx = idx(:);  tip = tip(:);
N = numel(x_ref);

T = st_tacke();
T = T(T(:,1) == zapis, :);
if isempty(T)
    error('Zapis %d nema merne tacke u st_tacke.m', zapis);
end

d60 = round(0.060 * fs);
dST_J = [];  dST_J60 = [];  dR = [];  Rref = [];

for k = 1:numel(idx)
    red = find(T(:,2) == tip(k), 1);
    if isempty(red), continue, end
    on  = idx(k) + round(T(red,3) * fs / 1000);
    J   = idx(k) + round(T(red,4) * fs / 1000);
    J60 = J + d60;
    if on < 1 || J60 > N, continue, end
    if idx(k)/fs < ivica || idx(k)/fs > N/fs - ivica, continue, end

    st_ref = [x_ref(J) - x_ref(on), x_ref(J60) - x_ref(on)];
    st_izl = [yf(J)    - yf(on),    yf(J60)    - yf(on)];
    r_ref  = max(x_ref(on:J)) - x_ref(on);
    r_izl  = max(yf(on:J))    - yf(on);

    dST_J(end+1, 1)   = 1000 * (st_izl(1) - st_ref(1));
    dST_J60(end+1, 1) = 1000 * (st_izl(2) - st_ref(2));
    dR(end+1, 1)      = 1000 * (r_izl - r_ref);
    Rref(end+1, 1)    = r_ref;
end

granR = 25 * ones(size(Rref));
vel = Rref > 0.5;
granR(vel) = max(0.05 * 1000 * Rref(vel), 40);

s.n       = numel(dR);
s.dST_J   = dST_J;
s.dST_J60 = dST_J60;
s.dR_uV   = dR;
s.dR_pct  = 100 * (dR / 1000) ./ Rref;
s.R_ref   = Rref;
s.izvanR  = abs(dR) > granR;

s.absST_J   = mean(abs(dST_J));
s.absST_J60 = mean(abs(dST_J60));
s.p25_J     = 100 * mean(abs(dST_J)   > 25);
s.p100_J    = 100 * mean(abs(dST_J)   > 100);
s.p25_J60   = 100 * mean(abs(dST_J60) > 25);
s.p100_J60  = 100 * mean(abs(dST_J60) > 100);
s.dR_sr     = mean(s.dR_pct);
s.absR      = mean(abs(s.dR_pct));
s.pR        = 100 * mean(s.izvanR);
end
