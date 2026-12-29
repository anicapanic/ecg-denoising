function [y, b] = filtri_pl2(x, fs, N, harmonici, f0, sirina)
% FILTRI_PL2  FIR filtar sa nepropusnim opsezima oko 50, 100 i 150 Hz.

    if nargin < 3 || isempty(N),         N = 1000;            end
    if nargin < 4 || isempty(harmonici), harmonici = [1 2 3]; end
    if nargin < 5 || isempty(f0),        f0 = 50;             end
    if nargin < 6 || isempty(sirina),    sirina = 4;          end
    if mod(N, 2) == 1, N = N + 1; end

    ivice = [];
    for k = harmonici
        fk = k * f0;
        pola = k * sirina / 2;
        if fk + pola >= fs/2, continue, end
        ivice = [ivice, fk - pola, fk + pola];
    end

    b = fir1(N, ivice / (fs/2), 'DC-1');

    x = x(:);
    D = N / 2;
    yp = fftfilt(b, [x; zeros(D, 1)]);
    y  = yp(D+1 : end);
end
