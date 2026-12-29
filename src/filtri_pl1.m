function [y, b, a] = filtri_pl1(x, fs, Q, harmonici, f0)
% FILTRI_PL1  IIR notch filtri na 50, 100 i 150 Hz, unapred-unazad.

    if nargin < 3 || isempty(Q),         Q = 30;            end
    if nargin < 4 || isempty(harmonici), harmonici = [1 2 3]; end
    if nargin < 5 || isempty(f0),        f0 = 50;           end

    y = x(:);
    b = 1;  a = 1;
    for k = harmonici
        fk = k * f0;
        if fk >= fs/2, continue, end
        w0 = fk / (fs/2);
        [bk, ak] = iirnotch(w0, w0/Q);
        y = filtfilt(bk, ak, y);
        b = conv(b, bk);  a = conv(a, ak);
    end
end
