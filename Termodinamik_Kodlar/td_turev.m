function [dVdT, d2VdT2, dVdP] = td_turev(i, T, P, p)
% TD_TUREV  V(T,P)'nin sayisal turevleri
dVdT   = (td_vliq(i,T+0.05,P,p) - td_vliq(i,T-0.05,P,p))/0.1;
d2VdT2 = (td_vliq(i,T+1,P,p) - 2*td_vliq(i,T,P,p) + td_vliq(i,T-1,P,p))/1;
dVdP   = (td_vliq(i,T,P+0.2,p) - td_vliq(i,T,P,p))/0.2;
end
