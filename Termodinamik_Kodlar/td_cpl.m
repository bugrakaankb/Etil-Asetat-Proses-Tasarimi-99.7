function Cp = td_cpl(i, T, p)
% TD_CPL  Sivi Cp, 1 atm (J/mol/K)
if ~isnan(p.CpL3(i,1))
    c = p.CpL3(i,:); Cp = p.R*(c(1) + c(2)*T + c(3)*T^2);
else
    Cp = p.CpLsabit(i);
end
end
