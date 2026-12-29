function zarez(f)
% ZAREZ  Decimalni zarez umesto decimalne tacke na slici.

if nargin < 1 || isempty(f), f = gcf; end
drawnow

zam = @(s) regexprep(s, '(\d)\.(\d)', '$1,$2');

for a = findall(f, 'Type', 'axes')'
    for o = [a.XAxis(:); a.YAxis(:)]'
        o.TickValues = o.TickValues;
        o.TickLabels = zam(o.TickLabels);
    end
end

for t = findall(f, 'Type', 'text')'
    t.String = zam(t.String);
end
for t = findall(f, 'Type', 'subplottext')'
    t.String = zam(t.String);
end

for L = findall(f, 'Type', 'legend')'
    L.String = zam(L.String);
end
end
