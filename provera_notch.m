% PROVERA_NOTCH  Poredjenje koeficijenata iirnotch sa notch filtrom drugog reda.
fs = 360;
for Q = [10 30 50]
    for f0 = [50 100 150]
        w0 = f0 / (fs/2);
        [bI, aI] = iirnotch(w0, w0/Q);

        W0 = pi * w0;  Bw = pi * w0/Q;
        a  = (1 - sin(Bw)) / cos(Bw);
        b  = cos(W0);
        bX = (1+a)/2 * [1, -2*b, 1];
        aX = [1, -b*(1+a), a];

        [H, w] = freqz(bX, aX, 2^18);
        ispod = w(abs(H).^2 < 0.5);
        fprintf('Q = %2d, f0 = %3d Hz: razlika koef. %.1e | sirina na -3 dB = %.4f x w0/Q\n', ...
            Q, f0, max(abs([bI - bX, aI - aX])), (max(ispod) - min(ispod)) / Bw);
    end
end
