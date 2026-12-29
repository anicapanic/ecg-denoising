function [y, baza, centar, nivo] = ukloni_baznu_liniju(x, R, fs, t_ms)
% UKLONI_BAZNU_LINIJU  Uklanja drift kubnim splajnom kroz tacke u PQ segmentu.

if nargin < 4 || isempty(t_ms), t_ms = -66; end
x = x(:);  R = R(:);  N = numel(x);
t_ms = t_ms(:);
if isscalar(t_ms), t_ms = t_ms * ones(size(R)); end

pola = round(0.010 * fs);
centar = R + round(t_ms * fs / 1000);
u = centar - pola >= 1 & centar + pola <= N;
centar = centar(u);
centar = unique(centar);
nivo = zeros(numel(centar), 1);
for k = 1:numel(centar)
    nivo(k) = mean(x(centar(k) - pola : centar(k) + pola));
end
if numel(centar) < 2
    error('Premalo tacaka (%d) za procenu bazne linije.', numel(centar));
end

t    = min(max((1:N)', centar(1)), centar(end));
baza = interp1(centar, nivo, t, 'spline');
y = x - baza;
end
