function ps = td_psat(i, T, p)
% TD_PSAT  Doyma basinci, bar (Antoine)
if p.antTip(i) == 1
    ps = exp(p.antA(i) - p.antB(i)./(T - 273.15 + p.antC(i))) / 100;
else
    ps = 10.^(p.antA(i) - p.antB(i)./(T + p.antC(i)));
end
end
