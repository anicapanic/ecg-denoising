function [indeksi, tipovi, jeOtkucaj] = ucitaj_anotacije(zapis, ekstenzija)
% UCITAJ_ANOTACIJE  Ucitava anotacije otkucaja (MIT format).

    if nargin < 2, ekstenzija = 'atr'; end

    fid = fopen([zapis '.' ekstenzija], 'r');
    if fid < 0
        error('Ne mogu da otvorim fajl %s.%s', zapis, ekstenzija);
    end
    A = fread(fid, [2 Inf], 'uint8')';
    fclose(fid);

    indeksi = zeros(size(A, 1), 1);
    tipovi  = zeros(size(A, 1), 1);
    n = 0;
    t = 0;
    i = 1;

    while i <= size(A, 1)
        tip      = bitshift(A(i,2), -2);
        interval = bitshift(bitand(A(i,2), 3), 8) + A(i,1);

        if tip == 0 && interval == 0
            break;

        elseif tip == 59
            visi  = A(i+1,1) + 256 * A(i+1,2);
            nizi  = A(i+2,1) + 256 * A(i+2,2);
            t = t + visi * 65536 + nizi;
            i = i + 3;

        elseif tip == 60 || tip == 61 || tip == 62
            i = i + 1;

        elseif tip == 63
            i = i + 1 + ceil(interval / 2);

        else
            t = t + interval;
            n = n + 1;
            indeksi(n) = t + 1;
            tipovi(n)  = tip;
            i = i + 1;
        end
    end

    indeksi = indeksi(1:n);
    tipovi  = tipovi(1:n);

    kodoviOtkucaja = [1:13, 34, 35, 38];
    jeOtkucaj = ismember(tipovi, kodoviOtkucaja);
end
