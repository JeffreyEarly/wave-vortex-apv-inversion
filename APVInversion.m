%% Load in a single snapshot of our mean flow & wave forced simulation
% wvt0 hold the initial data, wvt_ob holds the optimal balance state and
% wvt_res holds the residual
filename = "hydrostatic_mean_flow_and_wave_forced_day3000.nc";
% filename = "hydrostatic_mean_flow2x_and_wave_forced_day1000.nc";
wvt0 = WVTransform.waveVortexTransformFromFile(filename,shouldReadOnly=true);
wvt_bal = WVTransform.waveVortexTransformFromFile(filename,shouldReadOnly=true);
wvt_wave = WVTransform.waveVortexTransformFromFile(filename,shouldReadOnly=true);

%%

wvt_wave.A0 = wvt0.A0;
wvt_wave.Ap = wvt0.Ap;
wvt_wave.Am = wvt0.Am;

pvdiff = @(wvt) wvt.volumeIntegral( (wvt0.apv-wvt.apv).^2)/2;
create_row = @(wvt,name) string(sprintf("%s & %.6g & %.6g & %.6g & %.6g & %.6g & %.6g & %.6g \\\\ \n",name,wvt.exactTotalEnergy,wvt0.exactTotalEnergy-wvt.exactTotalEnergy,wvt.totalEnergy,wvt0.totalEnergy-wvt.totalEnergy,wvt.exactPotentialEnstrophy/wvt.f/wvt.f,(wvt0.exactPotentialEnstrophy-wvt.exactPotentialEnstrophy)/wvt.f/wvt.f, pvdiff(wvt)/wvt.f/wvt.f));

diagnostic_table = "name & $E$ (ape) & $E_0-E$ & $E$ (quadratic) & $E_0-E$ & $Z$  & $Z_0 - Z$  & $\frac{1}{2} \int_V \left(\textrm{pv} - \textrm{pv}_0\right)^2$ \\ \hline \hline" + newline;
diagnostic_table = diagnostic_table + create_row(wvt0,"1. initial state");

% record the initial decomposition
wvt_wave.A0(:) = 0;
diagnostic_table = diagnostic_table + create_row(wvt_bal,"linear decomposition");
diagnostic_table = diagnostic_table + create_decomp_row(wvt0,wvt_bal,wvt_wave,"decomp residuals",create_row);

APV_NL = wvt0.zeta_x .* wvt0.diffX(wvt0.eta_true) + wvt0.zeta_y .* wvt0.diffY(wvt0.eta_true) + wvt0.zeta_z .* wvt0.diffZG(wvt0.eta_true);

%%
du = wvt0.u - wvt_wave.u;
dv = wvt0.v - wvt_wave.v;
dw = wvt0.w - wvt_wave.w;
deta = wvt0.eta_true - wvt_wave.eta_true;
dAPV_NL_x = (wvt0.diffY(dw) - wvt0.diffZF(dv)).*wvt0.diffX(deta);
dAPV_NL_y = (wvt0.diffZF(du) - wvt0.diffX(dw)).*wvt0.diffY(deta);
dAPV_NL_z = (wvt0.diffX(dv) - wvt0.diffY(du)).*wvt0.diffZG(deta);

NL = APV_NL - dAPV_NL_x - dAPV_NL_y - dAPV_NL_z;

wvt_wave.A0 = wvt0.transformFromSpatialDomainWithFg(wvt0.transformFromSpatialDomainWithFourier(NL));

diagnostic_table = diagnostic_table + create_decomp_row(wvt0,wvt_bal,wvt_wave,"decomp residuals",create_row);

% Wave only vector version
energy_tot = wvt0.totalEnergy;
energy_wave = wvt_wave.totalEnergy;
cross_term_tot = sum( wvt0.Apm_TE_factor(:).*( conj(wvt0.Ap(:)).*wvt_wave.Ap(:) + conj(wvt0.Am(:)).*wvt_wave.Am(:) ) + wvt0.A0_TE_factor(:).*( conj(wvt0.A0(:)).*wvt_wave.A0(:) ) );
cross_term_wave = sum( wvt0.Apm_TE_factor(:).*( conj(wvt0.Ap(:)).*wvt_wave.Ap(:) + conj(wvt0.Am(:)).*wvt_wave.Am(:) ) );


a = energy_wave;
b = 2*real(cross_term_wave) - energy_wave;
c0 = energy_wave;
u = b*b - 4*a*c0 + 4*a*real(cross_term_tot);
v = 4*a*imag(cross_term_tot);
z_mag = sqrt(u*u+v*v);

r0 = -b/(2*a);
r1 = (sqrt(z_mag + u) + sqrt(-1)*sign(v)*sqrt(z_mag - u))/(2*a*sqrt(2));
epsilon = r0 + r1;

wvt_wave.Ap = wvt_wave.Ap + epsilon*wvt0.Ap;
wvt_wave.Am = wvt_wave.Am + epsilon*wvt0.Am;

% % Total vector version
% energy_tot = wvt0.totalEnergy;
% energy_wave = wvt_wave.totalEnergy;
% cross_term = sum( wvt0.Apm_TE_factor(:).*( conj(wvt0.Ap(:)).*wvt_wave.Ap(:) + conj(wvt0.Am(:)).*wvt_wave.Am(:) ) + wvt0.A0_TE_factor(:).*( conj(wvt0.A0(:)).*wvt_wave.A0(:) ) );
% 
% a = energy_tot;
% b = 2*real(cross_term) - energy_tot;
% c0 = energy_wave;
% u = b*b - 4*a*c0 + 4*a*real(cross_term);
% v = 4*a*imag(cross_term);
% z_mag = sqrt(u*u+v*v);
% 
% r0 = -b/(2*a);
% r1 = (sqrt(z_mag + u) + sqrt(-1)*sign(v)*sqrt(z_mag - u))/(2*a*sqrt(2));
% epsilon = r0 - r1;
% 
% wvt_wave.A0 = wvt_wave.A0 + epsilon*wvt0.A0;
% wvt_wave.Ap = wvt_wave.Ap + epsilon*wvt0.Ap;
% wvt_wave.Am = wvt_wave.Am + epsilon*wvt0.Am;

%
diagnostic_table = diagnostic_table + create_decomp_row(wvt0,wvt_bal,wvt_wave,"decomp residuals",create_row);

disp(diagnostic_table);

function updateResidual(wvt0,wvt_wave,wvt_bal)
wvt_bal.A0 = wvt0.A0 - wvt_wave.A0;
wvt_bal.Ap = wvt0.Ap - wvt_wave.Ap;
wvt_bal.Am = wvt0.Am - wvt_wave.Am;
end

function row_string = create_decomp_row(wvt0,wvt_balance,wvt_wave,name,create_row)
updateResidual(wvt0,wvt_wave,wvt_balance);

row_string = "\hline ";
row_string = row_string + create_row(wvt_balance,"balanced");
row_string = row_string + create_row(wvt_wave,"wave");

dE_quad = wvt0.totalEnergy - (wvt_balance.totalEnergy + wvt_wave.totalEnergy);
dE = wvt0.exactTotalEnergy - (wvt_balance.exactTotalEnergy + wvt_wave.exactTotalEnergy);
dZ = wvt0.exactPotentialEnstrophy - (wvt_balance.exactPotentialEnstrophy + wvt_wave.exactPotentialEnstrophy);

row_string = row_string + string(sprintf("%s & %.6g & — & %.6g & — & %.6g & — & — \\\\ \\hline \n", name,dE,dE_quad,dZ/wvt0.f/wvt0.f));
end