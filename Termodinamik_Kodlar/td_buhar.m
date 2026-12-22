function [Z, phi, HR, SR, CpR] = td_buhar(i, P, T, p)
% TD_BUHAR  Buhar fazi artik ozellikleri (virial veya asetik asit icin kimyasal teori)
if i == 2
    [Z, phi, HR] = td_asit(P, T, p);
    GR = p.R*T*log(phi); SR = (HR - GR)/T;
    [~,~,H1] = td_asit(P, T+0.5, p); [~,~,H2] = td_asit(P, T-0.5, p);
    CpR = (H1 - H2)/1.0;
else
    [B, dB, d2B] = td_virial(i, T, p);
    Z   = 1 + B*P/(p.Rv*T);
    phi = exp(B*P/(p.Rv*T));
    HR  = 0.1*P*(B - T*dB);     % cm3 bar -> J (x0.1)
    SR  = -0.1*P*dB;
    CpR = -0.1*T*P*d2B;
end
end
