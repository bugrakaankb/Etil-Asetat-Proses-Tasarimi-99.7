function r = ea_ct171(F,d,p,profil)
% Sabit yatak. Kinetik varsa kuru kutle bazli PFR, yoksa yalniz
% dengeye yaklasim senaryosu. Hicbir cikis debisine fit yapilmaz.
if nargin<4, profil=true; end
F=F(:); T=d.Tr+273.15; c=d.cat; nu=[-1;-1;1;1];
validateattributes(F,{'double'},{'real','finite','nonnegative','numel',4});
assert(all(F(1:2)>0) && d.approach>0 && d.approach<=1 && d.bed_m3>0)
r.catalyst=c.name;
[~,~,~,xeq,r.K]=ea_denge_reaktor(F,d.Tr,1);
r.Xeq=xeq*min(F(1:2))/F(2);
r.W_kg=d.bed_m3*c.dry_kg_per_bed_m3;
if ~isnan(r.W_kg), validateattributes(r.W_kg,{'double'},{'scalar','positive','finite'}); end
r.kinetic=~isempty(c.rate);
if r.kinetic
    assert(isfinite(r.W_kg),'CT171 icin isletme hacmi basina kuru kutle gerekli.')
    rate=@(z)c.rate((F+nu*z)/sum(F),T);
    opts=odeset('RelTol',1e-9,'AbsTol',1e-10);
    [w,z]=ode15s(@(~,z)3600*rate(z),linspace(0,r.W_kg,301),0,opts);
    assert(w(end)==r.W_kg && all(isfinite(z)) && all(z>=0 & z<=min(F(1:2))), ...
        'CT171 hiz modeli fiziksel aralikta cozulmedi.')
    r.xi=z(end); r.model="CT171_PFR";
else
    r.xi=d.approach*r.Xeq*F(2);
    r.model="denge_yaklasimi_senaryosu";
end
r.X=r.xi/F(2); r.Fout=F+nu*r.xi;
hf=[-483.52;-276;-480.57;-285.83]; % NIST WebBook, kJ/mol
r.Qrx=(1000*nu'*hf+nu'*p.Cpl(:)*(T-298.15))*r.xi/3600;
if ~profil, return; end
assert(c.D_m>0 && isfinite(c.D_m))
A=pi*c.D_m^2/4; L=d.bed_m3/A;
% Kinetik bilinmediginde sadece hidrolik taramasi icin dogrusal ilerleme.
if ~r.kinetic, z=linspace(0,r.xi,301)'; end
h=linspace(0,L,numel(z))'; rho=zeros(size(z)); mu=rho;
for i=1:numel(z)
    o=ea_sivi_ozellik(F+nu*z(i),T); rho(i)=o.rho; mu(i)=o.mu*1e-3;
end
q=(F.'*p.MW(:))./rho; u=q/A/3600;
r.LHSV=q(1)/d.bed_m3; r.tau_min=60/r.LHSV;
r.profile=table(h,z,q,u,rho,mu,'VariableNames', ...
    {'h_m','xi_kmol_h','Q_m3_h','u_m_s','rho_kg_m3','mu_Pa_s'});
mm=c.dp_wet_mm; e=c.void_fraction;
r.hydraulic_screen=isnan(mm)||isnan(e)||~r.kinetic;
if isnan(mm), mm=c.dp_reference_mm; end
if isnan(e), e=c.void_sweep; end
validateattributes(mm,{'double'},{'scalar','finite','positive'})
validateattributes(e,{'double'},{'nonempty','vector','finite','>',0,'<',1})
dp=mm/1000; e=e(:);
visc=trapz(h,150*mu.*u)/dp^2/1000.*(1-e).^2./e.^3;
inert=trapz(h,1.75*rho.*u.^2)/dp/1000.*(1-e)./e.^3;
loss=visc+inert;
r.ergun=table(e,repmat(mm,size(e)),visc,inert,loss,d.Pin-loss, ...
    repmat(r.hydraulic_screen,size(e)),'VariableNames', ...
    {'eps','dp_mm','visc_kPa','inert_kPa','bed_kPa','P_friction_only_kPa','scenario'});
r.summary=table(r.catalyst,r.model,d.bed_m3,c.D_m,L,r.LHSV,r.tau_min,r.X,r.Xeq, ...
    r.W_kg,r.Qrx,'VariableNames',{'Catalyst','Model','V_m3','D_m','L_m', ...
    'LHSV_h_inv','tau_min','X_EtOH','Xeq_reference','W_dry_kg','Qrx_kW'});
r.mass=ea_ct171_kutle(F,d);
r.summary.void_ref=r.mass.void_ref;
r.summary.rho_dry_proxy_kg_m3=r.mass.rho_dry_ref_kg_m3;
r.summary.W_dry_proxy_kg=r.mass.W_dry_ref_kg;
r.summary.X_goal_EtOH=r.mass.X_goal_EtOH;
r.summary.W_required_kg=r.mass.W_required_kg;
r.summary.kinetic_status=r.mass.status;
end
