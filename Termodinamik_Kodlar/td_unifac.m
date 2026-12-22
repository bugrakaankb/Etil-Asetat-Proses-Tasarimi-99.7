function [g, GE] = td_unifac(x, T, p)
% TD_UNIFAC  Orijinal UNIFAC aktivite katsayilari (SVNA Ek H formu). GE: J/mol
x = x(:)'; nu = p.uNu;
r = nu*p.uR'; q = nu*p.uQ'; r = r'; q = q';
J = r/sum(x.*r); Lq = q/sum(x.*q);
lnC = 1 - J + log(J) - 5*q.*(1 - J./Lq + log(J./Lq));
tau = exp(-p.uA(p.uAna, p.uAna)/T);             % alt grup x alt grup
e   = (nu .* repmat(p.uQ, size(nu,1), 1)) ./ repmat(q', 1, numel(p.uQ));   % bilesen x alt grup
beta = e*tau;                                    % bilesen x alt grup
theta = (x.*q)*e / sum(x.*q);                    % 1 x alt grup
s = theta*tau;
lnR = q .* (1 - sum(repmat(theta,size(nu,1),1).*beta./repmat(s,size(nu,1),1) - e.*log(beta./repmat(s,size(nu,1),1)), 2))';
g  = exp(lnC + lnR);
GE = p.R*T*sum(x.*log(g));
end
