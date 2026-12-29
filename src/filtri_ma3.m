function y = filtri_ma3(x, red, duzina)
% FILTRI_MA3  Savitzky-Golay filtar.

if nargin < 2 || isempty(red),    red    = 4;  end
if nargin < 3 || isempty(duzina), duzina = 17; end

y = sgolayfilt(x(:), red, duzina);
end
