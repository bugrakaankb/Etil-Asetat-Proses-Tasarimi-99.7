function [M, ad, durum, es] = td_karisim(saf, p)
% TD_KARISIM  Esterlesme dengesi ve denge karisiminin ozellikleri, her basincta.
% Besleme: 1 mol EtOH + 1 mol AcOH. Standart hal: saf sivi, 1 bar.
T = p.T; R = p.R; Rv = p.Rv; ATM = p.ATM; nu = p.nu;
dG0 = sum(nu.*p.dGf); K0 = exp(-dG0/(R*T));
xs  = @(e) [(1-e)/2, (1-e)/2, e/2, e/2];
s = cell(1,4); for i = 1:4, s{i} = td_doyma(i, T, p); end
ad = {'P_atm','K','K_basinc','donusum_ideal','donusum_UNIFAC', ...
      'x_EtOH','x_AcOH','x_EtOAc','x_H2O','g_EtOH','g_AcOH','g_EtOAc','g_H2O', ...
      'f_EtOH','f_AcOH','f_EtOAc','f_H2O','fhat_EtOH','fhat_AcOH','fhat_EtOAc','fhat_H2O', ...
      'GE','GE_RT','HE','SE','CpE','dGmix','V_ideal','Cp_karisim','Pkabarcik_atm', ...
      'y_EtOH','y_AcOH','y_EtOAc','y_H2O'};
n = numel(p.Patm); M = nan(n, numel(ad)); durum = cell(n,1);
for k = 1:n
    P = p.Patm(k)*ATM;
    poy = zeros(1,4);
    for i = 1:4, poy(i) = exp(integral(@(z) td_vliq(i,T,z,p), 1.0, P, 'ArrayValued', true)/(Rv*T)); end
    Kp = K0/prod(poy.^nu);
    eid = fzero(@(e) sum(nu.*log(xs(e))) - log(Kp), [1e-6, 1-1e-6]);
    e   = fzero(@(e) sum(nu.*log(xs(e).*td_unifac(xs(e),T,p))) - log(Kp), [1e-6, 1-1e-6]);
    x = xs(e); [g, GE] = td_unifac(x, T, p);
    % HE = -T^2 d(GE/T)/dT ; CpE = dHE/dT (sayisal)
    ge = @(TT) td_ge(x, TT, p);
    h = 0.5; HE = -T^2*((ge(T+h)/(T+h) - ge(T-h)/(T-h))/(2*h));
    HEf = @(TT) -TT^2*((ge(TT+h)/(TT+h) - ge(TT-h)/(TT-h))/(2*h));
    CpE = (HEf(T+1) - HEf(T-1))/2;
    fp = zeros(1,4); Vi = zeros(1,4); Cpi = zeros(1,4);
    for i = 1:4
        row = saf{i}(k,:);
        if P > s{i}.Psat
            fp(i) = row(25); Cpi(i) = row(13);
        else   % saf halde buhar: yari kararli sivi fugasitesi
            fp(i) = s{i}.phisat*s{i}.Psat*exp(td_vliq(i,T,s{i}.Psat,p)*(P - s{i}.Psat)/(Rv*T));
            Cpi(i) = td_cpl(i, T, p);
        end
        Vi(i) = td_vliq(i, T, P, p);
    end
    psv = [s{1}.Psat s{2}.Psat s{3}.Psat s{4}.Psat];
    Pb = sum(x.*g.*psv); y = x.*g.*psv/Pb;
    M(k,:) = [p.Patm(k), K0, Kp, eid, e, x, g, fp, x.*g.*fp, GE, GE/(R*T), HE, (HE-GE)/T, CpE, ...
              R*T*sum(x.*log(x.*g)), sum(x.*Vi), sum(x.*Cpi) + CpE, Pb/ATM, y];
    if P > Pb, durum{k} = 'Tamamen sivi'; else, durum{k} = 'Kismen buharlasir (P < Pkabarcik)'; end
end
xe = [0.25 0.25 0.25 0.25]; [es.gamma, es.GE] = td_unifac(xe, T, p);
end

function G = td_ge(x, T, p)
[~, G] = td_unifac(x, T, p);
end
