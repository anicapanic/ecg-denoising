function [sig, fs, tm, opis] = ucitaj_ekg(zapis, trajanje_s)
% UCITAJ_EKG  Ucitava EKG zapis (WFDB format 212).

    [folder, ~, ~] = fileparts(zapis);

    tekst  = fileread([zapis '.hea']);
    linije = strtrim(splitlines(tekst));
    linije = linije(~cellfun(@isempty, linije) & ~startsWith(linije, '#'));

    prva  = strsplit(linije{1});
    nsig  = str2double(prva{2});
    fs    = sscanf(prva{3}, '%f', 1);

    gain = zeros(1, nsig);
    base = zeros(1, nsig);
    opis = cell(1, nsig);
    for k = 1:nsig
        t = strsplit(linije{1 + k});
        datFajl = t{1};
        format  = str2double(t{2});
        if format ~= 212
            error('Podrzan je samo format 212, a zapis koristi format %d.', format);
        end
        gainStr  = t{3};
        gain(k)  = sscanf(gainStr, '%f', 1);
        if gain(k) == 0, gain(k) = 200; end
        adcZero  = str2double(t{5});
        tok = regexp(gainStr, '\(([-\d]+)\)', 'tokens');
        if isempty(tok)
            base(k) = adcZero;
        else
            base(k) = str2double(tok{1}{1});
        end
        if numel(t) >= 9
            opis{k} = strjoin(t(9:end), ' ');
        else
            opis{k} = sprintf('kanal %d', k);
        end
    end

    fid = fopen(fullfile(folder, datFajl), 'r');
    if fid < 0
        error('Ne mogu da otvorim fajl %s', fullfile(folder, datFajl));
    end
    B = fread(fid, [3 Inf], 'uint8')';
    fclose(fid);

    s1 = bitshift(bitand(B(:,2), 15), 8) + B(:,1);
    s2 = bitshift(bitshift(B(:,2), -4), 8) + B(:,3);

    s1(s1 > 2047) = s1(s1 > 2047) - 4096;
    s2(s2 > 2047) = s2(s2 > 2047) - 4096;

    sirovo = reshape([s1 s2]', [], 1);
    sirovo = sirovo(1 : floor(numel(sirovo) / nsig) * nsig);
    sirovo = reshape(sirovo, nsig, [])';

    sig = (sirovo - base) ./ gain;

    if nargin >= 2 && ~isempty(trajanje_s)
        N   = min(size(sig, 1), round(trajanje_s * fs));
        sig = sig(1:N, :);
    end

    tm = (0:size(sig, 1) - 1)' / fs;
end
