function [D, ad, faz] = td_saf(i, p)
% TD_SAF  Bir saf madde icin tum basinclarda ozellikler.
% D: satir = basinc, sutun = ad (asagida). faz: 'Sivi' / 'Buhar'
ad = {'P_atm','P_bar','V','V_Rackett','V_PR','V_idealgaz','Z','Z_PR','V_artik','rho', ...
      'beta','kappa','Cp','Cv','Cp_PR','Cp_idealgaz','Cp_artik','HR','SR','GR','HR_PR','SR_PR', ...
      'phi','phi_PR','f','f_PR','Poynting','dH','dS','dG','dU'};
T = p.T; R = p.R; Rv = p.Rv; ATM = p.ATM;
ps = td_psat(i, T, p); Cpig = p.Cpig(i);
Vrack = p.Vc(i)*p.Zc(i)^((1 - T/p.Tc(i))^(2/7));
% referans: 1 atm
[GRr, HRr, SRr] = artik(ATM); Vref = td_vliq(i, T, ATM, p);
n = numel(p.Patm); D = nan(n, numel(ad)); faz = cell(n,1);
for k = 1:n
    P = p.Patm(k)*ATM; sivi = P > ps;
    if sivi
        faz{k} = 'Sivi';
        V = td_vliq(i, T, P, p);
        [lnphi, GR, HR, SR, poyn] = td_sivi(i, P, T, p);
        [dVdT, ~, dVdP] = td_turev(i, T, P, p);
        beta = dVdT/V; kap = -dVdP/V;
        I2 = integral(@(x) d2(x), ATM, P, 'ArrayValued', true);
        Cp = td_cpl(i, T, p) - 0.1*T*I2;
        Cv = Cp - 0.1*T*V*beta^2/kap; Vr = Vrack;
    else
        faz{k} = 'Buhar';
        [Z, phi, HR, SR, CpR] = td_buhar(i, P, T, p);
        V = Z*Rv*T/P; lnphi = log(phi); GR = R*T*lnphi; poyn = NaN;
        beta = NaN; kap = NaN; Cp = Cpig + CpR; Cv = NaN; Vr = NaN;
    end
    [Zpr, Vpr, phipr, HRpr, SRpr] = td_pr(i, P, T, sivi, p);
    [~,~,~,H1] = td_pr(i, P, T+0.5, sivi, p); [~,~,~,H2] = td_pr(i, P, T-0.5, sivi, p);
    CpPR = Cpig + (H1 - H2)/1.0;
    Vig = Rv*T/P;
    dH = HR - HRr; dS = -R*log(P/ATM) + SR - SRr; dG = dH - T*dS; dU = dH - 0.1*(P*V - ATM*Vref);
    D(k,:) = [p.Patm(k), P, V, Vr, Vpr, Vig, P*V/(Rv*T), Zpr, V - Vig, p.M(i)/V, ...
              beta, kap, Cp, Cv, CpPR, Cpig, Cp - Cpig, HR, SR, GR, HRpr, SRpr, ...
              exp(lnphi), phipr, exp(lnphi)*P, phipr*P, poyn, dH, dS, dG, dU];
end

    function y = d2(x)
        [~, y] = td_turev(i, T, x, p);
    end
    function [GR, HR, SR] = artik(P)
        if P > ps
            [~, GR, HR, SR] = td_sivi(i, P, T, p);
        else
            [~, phi, HR, SR] = td_buhar(i, P, T, p); GR = R*T*log(phi);
        end
    end
end
