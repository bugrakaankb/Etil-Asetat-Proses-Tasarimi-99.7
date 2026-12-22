function V = td_dippr(i, T, p)
% TD_DIPPR  Doymus sivi molar hacmi, cm3/mol (DIPPR 105, Perry 8. baski)
c = p.dippr(i,:);
V = 1e6 ./ (c(1) ./ c(2).^(1 + (1 - T./c(3)).^c(4)));
end
