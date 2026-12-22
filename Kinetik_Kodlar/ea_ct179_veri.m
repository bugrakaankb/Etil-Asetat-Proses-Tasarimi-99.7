function c=ea_ct179_veri()
% Hangx et al., INTINT D22 (2001), Table 1. Order: HAc,EtOH,EtOAc,H2O.
% kmol/(kg_cat s), J/mol. Fit at 55 and 65 degC.
c.name="Purolite CT179";
% [13] Lai et al., Table 3A doi:10.1016/j.ces.2006.10.019 (kinetic constants only).
c.A=[4240 455000]; c.E=[48300 66200]; c.R=8.314;
% Screening assumptions, not measured properties of this packed bed.
% [14] doi:10.1016/j.seppur.2022.121755 tray density context, bed loading assumed here.
c.loading_kg_m3=770;
c.D_m=1.90; c.dp_reference_mm=1; c.dp_wet_mm=NaN;
c.void_sweep=[0.40 0.45 0.50]; c.void_fraction=NaN;
end
