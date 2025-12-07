%% Load in a single snapshot of our mean flow & wave forced simulation
% wvt0 hold the initial data, wvt_ob holds the optimal balance state and
% wvt_res holds the residual
filename = "hydrostatic_mean_flow_and_wave_forced_day3000.nc";
% filename = "hydrostatic_mean_flow2x_and_wave_forced_day1000.nc";
wvt0 = WVTransform.waveVortexTransformFromFile(filename,shouldReadOnly=true);
wvt_bal = WVTransform.waveVortexTransformFromFile(filename,shouldReadOnly=true);
wvt_wave = WVTransform.waveVortexTransformFromFile(filename,shouldReadOnly=true);

%%
pvdiff = @(wvt) wvt.volumeIntegral( (wvt0.apv-wvt.apv).^2)/2;
create_row = @(wvt,name) string(sprintf("%s & %.6g & %.6g & %.6g & %.6g & %.6g & %.6g & %.6g \\\\ \n",name,wvt.exactTotalEnergy,wvt0.exactTotalEnergy-wvt.exactTotalEnergy,wvt.totalEnergy,wvt0.totalEnergy-wvt.totalEnergy,wvt.exactPotentialEnstrophy/wvt.f/wvt.f,(wvt0.exactPotentialEnstrophy-wvt.exactPotentialEnstrophy)/wvt.f/wvt.f, pvdiff(wvt)/wvt.f/wvt.f));

diagnostic_table = "name & $E$ (ape) & $E_0-E$ & $E$ (quadratic) & $E_0-E$ & $Z$  & $Z_0 - Z$  & $\frac{1}{2} \int_V \left(\textrm{pv} - \textrm{pv}_0\right)^2$ \\ \hline \hline" + newline;
diagnostic_table = diagnostic_table + create_row(wvt0,"1. initial state");

% record the initial decomposition
wvt_wave.A0(:) = 0;
diagnostic_table = diagnostic_table + create_row(wvt_bal,"linear decomposition");
diagnostic_table = diagnostic_table + create_decomp_row(wvt0,wvt_bal,wvt_wave,"decomp residuals",create_row);

APV_NL = wvt0.zeta_x .* wvt0.diffX(wvt0.eta_true) + wvt0.zeta_y .* wvt0.diffY(wvt0.eta_true) + wvt0.zeta_z .* wvt0.diffZG(wvt0.eta_true);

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

% Remove *all* existing forcing, and add in the special ramped nonlinear
% advection function. The ramp time is the only free parameter.
% wvt_ob.removeAllForcing;
% ramp = WVRampedNonlinearAdvection(wvt_ob,t0=wvt_ob.t,rampTime=wvt_ob.inertialPeriod/1);
% wvt_ob.addForcing(ramp);
% 
% model = WVModel(wvt_ob);
% 
% %% Optimal balance!
% iterations = 1;
% for i=1:iterations
%     % 1. save the vortex coefficients
%     A0 = wvt_ob.A0;
%     % 2. integrate backwards in time to the linear end
%     model.integrateToTime(ramp.t0-ramp.rampTime, shouldAllowBackwardsIntegration=true);
%     diagnostic_table = diagnostic_table + create_row(wvt_ob,"2. backwards integration");
%     % 3. zero out the wave coefficients
%     wvt_ob.Ap(:) = 0; wvt_ob.Am(:) = 0;
%     diagnostic_table = diagnostic_table + create_row(wvt_ob,"3. geostrophic projection");
%     % 4. integrate forwards in time to the non-linear end
%     model.integrateToTime(ramp.t0);
%     diagnostic_table = diagnostic_table + create_row(wvt_ob,"4. forward integration");
%     diagnostic_table = diagnostic_table + create_decomp_row(wvt0,wvt_ob,wvt_res,"decomp residuals",create_row);
%     % 5. set the basepoint
%     wvt_ob.A0 = A0;
%     diagnostic_table = diagnostic_table + create_row(wvt_ob,"5. exchange basepoint");
%     diagnostic_table = diagnostic_table + create_decomp_row(wvt0,wvt_ob,wvt_res,"decomp residuals",create_row);
% end

%% Now lets construct the residual, and compare to the original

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