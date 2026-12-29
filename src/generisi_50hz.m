function pl = generisi_50hz(N, fs)
% GENERISI_50HZ  Mrezna smetnja prema formuli (3.1).

t = (0:N-1)' / fs;

f = 50 + 0.2*sin(2*pi*0.05*t);
faza = 2*pi*cumsum(f) / fs;
A = 1 + 0.1*sin(2*pi*0.1*t);

pl = A .* sin(faza) + 0.1*sin(2*faza) + 0.2*sin(3*faza);
end
