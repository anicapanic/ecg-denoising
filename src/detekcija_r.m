function [R, info] = detekcija_r(x, fs)
% DETEKCIJA_R  Detekcija QRS kompleksa, algoritam Pan i Tompkins.

    x = x(:);
    N = numel(x);

    [b, a] = butter(2, [5 15] / (fs/2), 'bandpass');
    xf = filtfilt(b, a, x);

    d = zeros(N, 1);
    d(3:N-2) = (fs/8) * (-xf(1:N-4) - 2*xf(2:N-3) + 2*xf(4:N-1) + xf(5:N));

    s = d.^2;

    W = round(0.150 * fs);
    mwi = filter(ones(W, 1) / W, 1, s);

    ref = round(0.200 * fs);
    [pk, lok] = findpeaks(mwi, 'MinPeakDistance', ref);

    p0 = mwi(1:min(N, round(2*fs)));
    SPKI = max(p0);
    NPKI = mean(p0);

    Rint = [];
    nagib = [];
    sum_lok = [];  sum_pk = [];
    thr1_hist = zeros(size(pk));

    for i = 1:numel(pk)
        THR1 = NPKI + 0.25 * (SPKI - NPKI);
        THR2 = 0.5 * THR1;

        if numel(Rint) >= 2
            RRsr = mean(diff(Rint(max(1, end-8):end)));
            if lok(i) - Rint(end) > 1.66 * RRsr
                kand = find(sum_lok > Rint(end) + ref & sum_lok < lok(i) & sum_pk > THR2);
                if ~isempty(kand)
                    [~, j] = max(sum_pk(kand));
                    jj = kand(j);
                    Rint(end+1) = sum_lok(jj);
                    nagib(end+1) = max(abs(d(max(1, sum_lok(jj)-W+1):sum_lok(jj))));
                    SPKI = 0.25 * sum_pk(jj) + 0.75 * SPKI;
                    sum_lok(jj) = [];  sum_pk(jj) = [];
                    THR1 = NPKI + 0.25 * (SPKI - NPKI);
                end
            end
        end
        thr1_hist(i) = THR1;

        nag = max(abs(d(max(1, lok(i)-W+1):lok(i))));
        if pk(i) > THR1
            if ~isempty(Rint) && lok(i) - Rint(end) < round(0.360*fs) && nag < 0.5 * nagib(end)
                NPKI = 0.125 * pk(i) + 0.875 * NPKI;
                continue
            end
            Rint(end+1) = lok(i);
            nagib(end+1) = nag;
            SPKI = 0.125 * pk(i) + 0.875 * SPKI;
            sum_lok = [];  sum_pk = [];
        else
            NPKI = 0.125 * pk(i) + 0.875 * NPKI;
            sum_lok(end+1) = lok(i);
            sum_pk(end+1) = pk(i);
        end
    end

    Rint = sort(Rint(:));
    R = zeros(size(Rint));
    for k = 1:numel(Rint)
        o = max(1, Rint(k)-W+1) : Rint(k);
        [~, m] = max(abs(xf(o)));
        R(k) = o(m);
    end
    R = unique(R);

    info.xf = xf;  info.d = d;  info.mwi = mwi;
    info.pk = pk;  info.lok = lok;  info.thr1 = thr1_hist;  info.Rint = Rint;
end
