function r=ea_ct179(F,d,p,profil)
% Isothermal packed bed. F in kmol/h, W in kg on the kinetic basis.
if nargin<4, profil=true; end
F=F(:); T=d.Tr+273.15; c=d.cat; nu=[-1;-1;1;1];
validateattributes(F,{'double'},{'real','finite','nonnegative','numel',4});
validateattributes([T d.bed_m3 c.loading_kg_m3 c.D_m],{'double'},{'real','finite','positive','numel',4});
assert(all(F(1:2)>0) && c.name=="Purolite CT179")
r.catalyst=c.name; r.model="CT179_PFR"; r.kinetic=true;
r.W_kg=d.bed_m3*c.loading_kg_m3;
k=c.A.*exp(-c.E/(c.R*T)); r.K=k(1)/k(2);
rate=@(x) k(1)*max(x(1),0)^1.5*x(2)-k(2)*x(3)*x(4);
net=@(s) rate((F+nu*s)/sum(F));
lo=-min(F(3:4)); hi=min(F(1:2));
eq=fzero(net,[lo hi]); r.Xeq=eq/F(2);
grid=[0 r.W_kg];
if profil, grid=linspace(0,r.W_kg,301); end
[w,z]=ode45(@(~,s)3600*net(s),grid,0,odeset('RelTol',1e-10,'AbsTol',1e-11));
assert(w(end)==r.W_kg && all(isfinite(z)) && all(z>=min(0,eq)-1e-7 & z<=max(0,eq)+1e-7))
z=max(min(0,eq),min(max(0,eq),z));
r.xi=z(end);
r.X=r.xi/F(2); r.Fout=F+nu*r.xi;
% [1] NIST SRD 69 doi:10.18434/T4D303. Liquid formation enthalpies at 298.15 K.
hf=[-483.52;-276;-480.57;-285.83]; % NIST WebBook, kJ/mol
r.Qrx=(1000*nu'*hf+nu'*p.Cpl(:)*(T-298.15))*r.xi/3600;
if ~profil, return; end
assert(c.D_m>0 && isfinite(c.D_m))
A=pi*c.D_m^2/4; L=d.bed_m3/A;
h=linspace(0,L,numel(z))'; rho=zeros(size(z)); mu=rho;
for i=1:numel(z)
    o=ea_sivi_ozellik(F+nu*z(i),T); rho(i)=o.rho; mu(i)=o.mu*1e-3;
end
q=(F.'*p.MW(:))./rho; u=q/A/3600;
r.LHSV=q(1)/d.bed_m3; r.tau_min=60/r.LHSV;
r.profile=table(h,z,q,u,rho,mu,'VariableNames', ...
    {'h_m','xi_kmol_h','Q_m3_h','u_m_s','rho_kg_m3','mu_Pa_s'});
mm=c.dp_wet_mm; e=c.void_fraction;
r.hydraulic_screen=isnan(mm)||isnan(e);
if isnan(mm), mm=c.dp_reference_mm; end
if isnan(e), e=c.void_sweep; end
validateattributes(mm,{'double'},{'scalar','finite','positive'})
validateattributes(e,{'double'},{'nonempty','vector','finite','>',0,'<',1})
dp=mm/1000; e=e(:);
% [14] Ergun equation review doi:10.1155/2014/548482. Bed inputs are assumptions.
visc=trapz(h,150*mu.*u)/dp^2/1000.*(1-e).^2./e.^3;
inert=trapz(h,1.75*rho.*u.^2)/dp/1000.*(1-e)./e.^3;
loss=visc+inert;
r.ergun=table(e,repmat(mm,size(e)),visc,inert,loss,d.Pin-loss, ...
    repmat(r.hydraulic_screen,size(e)),'VariableNames', ...
    {'eps','dp_mm','visc_kPa','inert_kPa','bed_kPa','P_friction_only_kPa','scenario'});
r.summary=table(r.catalyst,r.model,d.bed_m3,c.D_m,L,r.LHSV,r.tau_min,r.X,r.Xeq, ...
    r.W_kg,r.Qrx,'VariableNames',{'Catalyst','Model','V_m3','D_m','L_m', ...
    'LHSV_h_inv','tau_min','X_EtOH','Xeq_reference','W_cat_kg','Qrx_kW'});
r.summary.kf_kmol_kg_s=k(1); r.summary.kr_kmol_kg_s=k(2);
r.summary.extrapolated=d.Tr<55 || d.Tr>65;
r.profile.W_cat_kg=w;
end
