function [y, amp, mu] = filtri_pl3(x, fs, Q, harmonici, f0)
% FILTRI_PL3  Adaptivni LMS filtar sa sinusnom referencom.

    if nargin < 3 || isempty(Q),         Q = 30;              end
    if nargin < 4 || isempty(harmonici), harmonici = [1 2 3]; end
    if nargin < 5 || isempty(f0),        f0 = 50;             end

    x = x(:);  N = numel(x);  n = (0:N-1)';
    harmonici = harmonici(harmonici*f0 < fs/2);
    K = numel(harmonici);

    R  = zeros(N, 2*K);
    mu = zeros(1, 2*K);
    for i = 1:K
        k = harmonici(i);
        R(:, 2*i-1) = cos(2*pi*k*f0*n/fs);
        R(:, 2*i)   = sin(2*pi*k*f0*n/fs);
        mu(2*i-1:2*i) = pi * (k*f0/Q) / fs;
    end

    w   = zeros(1, 2*K);
    y   = zeros(N, 1);
    amp = zeros(N, K);
    for m = 1:N
        r = R(m, :);
        e = x(m) - w * r';
        y(m) = e;
        w = w + 2 * mu .* e .* r;
        amp(m, :) = sqrt(w(1:2:end).^2 + w(2:2:end).^2);
    end

    y = y * (1 - sum(mu(1:2:end)));
end
