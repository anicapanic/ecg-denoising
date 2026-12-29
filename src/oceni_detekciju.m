function o = oceni_detekciju(Rdet, Rann, fs, tol, t1, t2)
% OCENI_DETEKCIJU  Poredjenje detektovanih otkucaja sa anotacijama baze.

    if nargin < 4 || isempty(tol), tol = 0.150; end
    if nargin < 5 || isempty(t1),  t1 = -Inf;  end
    if nargin < 6 || isempty(t2),  t2 = Inf;   end

    Rdet = sort(Rdet(:));  Rann = sort(Rann(:));
    T = round(tol * fs);
    iskoriscen = false(size(Rdet));
    uparen = false(size(Rann));

    for k = 1:numel(Rann)
        raz = abs(Rdet - Rann(k));
        raz(iskoriscen) = Inf;
        [mr, j] = min(raz);
        if ~isempty(mr) && mr <= T
            iskoriscen(j) = true;
            uparen(k) = true;
        end
    end

    uA = Rann/fs > t1 & Rann/fs < t2;
    uD = Rdet/fs > t1 & Rdet/fs < t2;

    o.TP = sum(uparen & uA);
    o.FN = sum(~uparen & uA);
    o.FP = sum(~iskoriscen & uD);
    o.Se = 100 * o.TP / (o.TP + o.FN);
    o.PP = 100 * o.TP / (o.TP + o.FP);
    o.lazni = Rdet(~iskoriscen & uD);
    o.propusteni = Rann(~uparen & uA);
end
