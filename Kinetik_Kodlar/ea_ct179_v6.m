function ea_ct179_v6
% R-101 / U6. Kaynak ve kabuller: OKUBENI.md
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'Formuller'),fullfile(root,'Proses_V6'));
Y=ea_yol(); V=ea_v6_veri(); M=load(fullfile(Y.deg,'proses_v6.mat'),'kin');
k=V.R; k.k1_75=M.kin.k1_75; k.nadim=301;
F=V.S.S8.F; target=V.S.S9.F; R=ea_kinetik_reaktor(F,k);
assert(max(abs(R.Fout-target))<0.02,'V6 kinetik kalibrasyonunu kontrol edin');
T=k.T_C+273.15; D=1.9; A=pi*D^2/4; L=k.V/A;
% CT179: ea_katalizor_karsilastirma ile ayni kinetik, kmol/kg/s
a=4.24e3*exp(-48300/(8.314*T)); b=4.55e5*exp(-66200/(8.314*T));
x=@(z) (F+[-1;-1;1;1]*z)/sum(F);
rate=@(y) a*y(1)^1.5*y(2)-b*y(3)*y(4);
eq=fzero(@(z) rate(x(z)),[0 min(F(1:2))]);
goal=F(2)-target(2);
if goal>=eq
 W=NaN; Fc=R.prof.F; v=R.prof.V(:); z=F(2)-Fc(:,2);
else
W=integral(@(z) arrayfun(@(s) 1/(3600*rate(x(s))),z),0,goal);
[v,z]=ode45(@(~,s) 3600*W/k.V*rate(x(s)),linspace(0,k.V,301),0,odeset('RelTol',1e-9,'AbsTol',1e-10));
assert(abs(z(end)-goal)<1e-4);
Fc=F.'+z*[-1 -1 1 1];
end
q=Fc*R.Vm; u=q/A/3600;
rho=zeros(size(v)); mu=rho; p=ea_props();
for i=1:length(v)
 o=ea_sivi_ozellik(x(z(i)),T); mu(i)=o.mu/1000; rho(i)=Fc(i,:)*p.MW(:)/q(i);
end
h=v/A; rows=[];
for e=[0.40 0.45 0.50]
 for mm=[0.6 1 1.4]
 d=mm/1000;
 visc=cumtrapz(h,150*mu.*u*(1-e)^2/(e^3*d^2))/1000;
 inert=cumtrapz(h,1.75*rho.*u.^2*(1-e)/(e^3*d))/1000;
 dp=visc+inert;
 rows(end+1,:)=[e mm visc(end) inert(end) dp(end) k.Pin_kPa-dp(end) k.dP_kPa-dp(end) NaN];
 if e==0.45 && mm==1
 P=table(h,z,q,u,rho,mu,dp,k.Pin_kPa-dp,'VariableNames',{'h_m','xi_kmol_h','Q_m3_h','u_m_s','rho_kg_m3','mu_Pa_s','dP_kPa','P_friction_only_kPa'});
 end
 end
end
% D^(-4) viskoz ve D^(-6) atalet, sabit hacim
for i=1:size(rows,1)
 rows(i,8)=fzero(@(t) rows(i,3)*(D/t)^4+rows(i,4)*(D/t)^6-k.dP_kPa,[0.1 10]);
end
G=array2table(rows,'VariableNames',{'eps','dp_mm','visc_kPa','inert_kPa','bed_kPa','Pout_kPa','remaining_kPa','D_at_budget_m'});
B=table(F,target,R.Fout,'VariableNames',{'S8','S9','V6_model'},'RowNames',{'HAc','EtOH','EtOAc','H2O'});
S=table(k.V,D,L,q(1)/k.V,goal/F(2),eq/F(2),W,W/k.V,k.dP_kPa,R.Q,V.Q.R_Q,'VariableNames',{'V_m3','D_m','L_m','LHSV_h_inv','X_goal','Xeq_CT','W_required_kg','loading_required_kg_m3','CC_dP_kPa','V6_Q_kW','CC_Q_kW'});
out=fullfile(Y.deg,'ct179_v6');
writetable(S,[out '.csv']); writetable(G,[out '_ergun.csv']); writetable(P,[out '_profil.csv']); writetable(B,[out '_akis.csv'],'WriteRowNames',true);
disp(S);disp(G)
end

