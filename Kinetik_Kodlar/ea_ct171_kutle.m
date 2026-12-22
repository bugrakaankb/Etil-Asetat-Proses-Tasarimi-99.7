function b=ea_ct171_kutle(F,d)
% R-101 kuru dolum, sisme duyarliligi ve ters PFR boyutlandirmasi.
% Proje kokunden: addpath('Reaktor'); b=ea_ct171_kutle();
% Istege bagli: F [HAc;EtOH;EtOAc;H2O] kmol/h ve d=ea_v7_girdi().
% Yalniz MATLAB. Dolum tahmini reaksiyon hizina geri beslenmez.
if nargin==0
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'V7'));
    M=ea_v7(''); b=M.R.mass;
    disp(b.cases); return
end
F=F(:); c=d.cat; T=d.Tr+273.15;
validateattributes(F,{'double'},{'finite','nonnegative','numel',4})
assert(all(F(1:2)>0) && d.approach>0 && d.approach<=1)
validateattributes(d.bed_m3,{'double'},{'finite','positive','scalar'})
validateattributes(c.pore_volume_mL_g,{'double'},{'finite','positive','scalar'})
validateattributes(c.proxy_skeletal_kg_m3,{'double'},{'finite','positive','scalar'})
e=c.void_fraction;
if isnan(e), e=c.void_sweep; end
validateattributes(e,{'double'},{'vector','nonempty','finite','>',0,'<',1})
validateattributes(c.volume_ratios,{'double'},{'vector','nonempty','finite','positive'})
% Tane hacmi / kuru kutle = kati hacmi / kg + gozenek hacmi / kg.
% Bir mL/g = 1e-3 m3/kg. Taneler arasi bosluk yalniz bir kez uygulanir.
b.proxy_skeletal_kg_m3=c.proxy_skeletal_kg_m3;
vp=c.pore_volume_mL_g*1e-3;
b.dry_particle_est_kg_m3=1/(1/c.proxy_skeletal_kg_m3+vp);
[epsBed,volRatio]=ndgrid(e,unique([1 c.volume_ratios(:)']));
epsBed=epsBed(:); volRatio=volRatio(:);
rho=(1-epsBed).*b.dry_particle_est_kg_m3./volRatio;
W=d.bed_m3*rho; % kg kuru recine, yatak hacmi sabit
b.W_measured_basis_kg=d.bed_m3*c.dry_kg_per_bed_m3;
if ~isnan(b.W_measured_basis_kg)
    validateattributes(b.W_measured_basis_kg,{'double'},{'finite','positive','scalar'})
end

% Kinetik hedef: proje denge modelinin d.approach kadari.
% Kx termodinamik referanstir. Buradan Arrhenius A ya da Ea bulunamaz.
[~,~,~,Xeq,K]=ea_denge_reaktor(F,d.Tr,1);
goal=d.approach*Xeq*min(F(1:2)); b.X_goal_EtOH=goal/F(2);
b.T_C=d.Tr; b.Kx_reference=K;
% Gereken hiz olcegi icin varsayimsal tersinir mol kesri modeli:
% r = kf*(xHAc*xEtOH - xEtOAc*xH2O/Kx). kf [kmol/(kg_kuru s)].
% Bu katsayilar hedef esigidir. CT171 icin olculmus kinetik degildir.
force=@(z)((F(1)-z).*(F(2)-z)-(F(3)+z).*(F(4)+z)/K)/sum(F)^2;
if d.approach==1
    b.kfW_required_kmol_s=Inf;
else
    assert(force(goal)>0,'Hedef ileri hiz bolgesinde degil.')
    b.kfW_required_kmol_s=integral(@(z)1./force(z),0,goal,'RelTol',1e-9)/3600;
end
kf=b.kfW_required_kmol_s./W;
b.cases=table(epsBed,volRatio,rho,W,kf,kf/K,'VariableNames', ...
    {'void_fraction','particle_volume_ratio','rho_est_dry_kg_m3','W_est_dry_kg', ...
    'kf_needed_kmol_kg_s','kr_needed_kmol_kg_s'});
% Orta bosluk senaryosu, sisme yok. Gercek isletme yogunlugu ayri tutulur.
i=ceil(numel(e)/2);
b.void_ref=epsBed(i); b.rho_dry_ref_kg_m3=(1-b.void_ref)*b.dry_particle_est_kg_m3;
b.W_dry_ref_kg=b.rho_dry_ref_kg_m3*d.bed_m3;
b.kf_dry_ref_needed=b.kfW_required_kmol_s/b.W_dry_ref_kg;
b.kr_dry_ref_needed=b.kf_dry_ref_needed/K;

% Kuru kutle bazli bagimsiz, dogrulanmis kinetik verilirse gercek
% ters PFR integrali. Kesintisiz ve ilk dengeye dek pozitif net hiz.
b.W_required_kg=NaN; b.status="CT171_hiz_verisi_yok";
if isempty(c.rate), return; end
nu=[-1;-1;1;1];
rate=@(z)c.rate((F+nu*z)/sum(F),T);
sample=arrayfun(rate,linspace(0,goal,301));
assert(isreal(sample) && all(isfinite(sample)),'Gecersiz CT171 hizi.')
if any(sample<=0)
    b.W_required_kg=Inf; b.status="hedefe_sonlu_kutleyle_ulasilamiyor";
    return
end
b.W_required_kg=integral(@(z)arrayfun(@(v)inverse_rate(rate,v),z), ...
    0,goal,'RelTol',1e-9);
assert(isfinite(b.W_required_kg) && b.W_required_kg>0)
b.status="CT171_hiz_integrali";
end

function y=inverse_rate(rate,z)
v=rate(z);
assert(isfinite(v) && isreal(v) && v>0,'Net ileri hiz pozitif olmali.')
y=1/(3600*v);
end
