load('test_table');
% run buildLME.m first
 
EntropyCorr = corr(test_table.EntropyIn_within,test_table.EntropyOut_within)
SlopeEntOutCorr = corr(test_table.Slope_within,test_table.EntropyOut_within)
SlopeEntInCorr = corr(test_table.Slope_within,test_table.EntropyIn_within)

mdl0 = fitlme(test_table,['Slope ~ isSOZ + Density + AgeCentered + CorticalDiv', ...
' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);

mdl1 = fitlme(test_table,['Slope ~ Density + EntropyIn + EntropyOut + AgeCentered + CorticalDiv', ...
    ' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);

mdl2 = fitlme(test_table,['Slope ~ isSOZ + Density + EntropyIn + EntropyOut + AgeCentered + CorticalDiv', ...
    ' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);

tmp = compare(mdl1, mdl2);
chi2 = double(tmp.LRStat(2));
pval =  double(tmp.pValue(2));
fprintf(['Variance of 1/f explained by isSOZ after controlling for H_in & H_out:\n' ...
    'chi2 = %.4g, p = %.4g\n\n'], chi2, pval);

mdl3 = fitlme(test_table,['EntropyIn ~ Density + Slope + EntropyOut + AgeCentered + CorticalDiv', ...
    ' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);
 
mdl4 = fitlme(test_table,['EntropyIn ~ isSOZ + Density + Slope + EntropyOut + AgeCentered + CorticalDiv', ...
    ' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);

tmp = compare(mdl3, mdl4);
chi2 = double(tmp.LRStat(2));
pval =  double(tmp.pValue(2));
fprintf(['Variance of H_in explained by isSOZ after controlling for 1/f & H_out:\n' ...
    'chi2 = %.4g, p = %.4g\n\n'], chi2, pval);

mdl5 = fitlme(test_table,['EntropyOut ~ Density + Slope + EntropyIn + AgeCentered + CorticalDiv', ...
    ' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);

mdl6 = fitlme(test_table,['EntropyOut ~ isSOZ + Density + Slope + EntropyIn + AgeCentered + CorticalDiv', ...
    ' + (1 | PatientID) + (1 | PatientID:CorticalDiv)']);

tmp = compare(mdl5, mdl6);
chi2 = double(tmp.LRStat(2));
pval =  double(tmp.pValue(2));
fprintf(['Variance of H_out explained by isSOZ after controlling for 1/f & H_in:\n' ...
    'chi2 = %.4g, p = %.4g\n\n'], chi2, pval);

pairs = {mdl1,mdl2,'1/f slope'; mdl3,mdl4,'H_in'; mdl5,mdl6,'H_out'};
for k = 1:3
    [m0,c0] = r2lme(pairs{k,1});  [m1,c1] = r2lme(pairs{k,2});
    fprintf('%-9s marginal R2 %.4f -> %.4f (delta %.4f); conditional R2 %.3f -> %.3f (delta %.4f)\n', ...
        pairs{k,3}, m0, m1, m1-m0, c0, c1, c1-c0);
end