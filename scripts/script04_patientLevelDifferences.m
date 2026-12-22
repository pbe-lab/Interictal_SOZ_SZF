%% generate patient summaries fig 2abc
load('test_table');

a = generatepatientsummaries(test_table,"Slope");
b = generatepatientsummaries(test_table,"EntropyIn");
c = generatepatientsummaries(test_table,"EntropyOut");

disp(a.pos);
disp(b.neg);
disp(c.neg);
%%
function out = generatepatientsummaries(datatable, param)

green = [0.60 0.85 0.60]*0.7;
violet = [0.75 0.60 0.90]*0.7;

patients = unique(datatable.PatientID);

SOZ_mean = nan(length(patients),1);
nSOZ_mean = nan(length(patients),1);
figure('Color','w','Position',[100,100,500,800]); hold on;
for pttt = 1:length(patients)

    pt_tbl = datatable(...
        datatable.PatientID == patients(pttt),:);

    if strcmp(param,"Slope")
        SOZ_mean(pttt) = mean(pt_tbl.Slope(pt_tbl.isSOZ == '1'));
        nSOZ_mean(pttt) = mean(pt_tbl.Slope(pt_tbl.isSOZ == '0'));
        ylabel('1/f slope', 'FontWeight', 'bold');

    elseif strcmp(param,"EntropyIn")
        SOZ_mean(pttt) = mean(pt_tbl.EntropyIn(pt_tbl.isSOZ == '1'));
        nSOZ_mean(pttt) = mean(pt_tbl.EntropyIn(pt_tbl.isSOZ == '0'));
        ylabel('H_{in}', 'FontWeight', 'bold');
       ylim([0.75 1.01])

    elseif strcmp(param,"EntropyOut")
        SOZ_mean(pttt) = mean(pt_tbl.EntropyOut(pt_tbl.isSOZ == '1'));
        nSOZ_mean(pttt) = mean(pt_tbl.EntropyOut(pt_tbl.isSOZ == '0'));
        ylabel('H_{out}', 'FontWeight', 'bold');
     

    elseif strcmp(param,"Intercept")
        SOZ_mean(pttt) = mean(pt_tbl.Intercept(pt_tbl.isSOZ == '1'));
        nSOZ_mean(pttt) = mean(pt_tbl.Intercept(pt_tbl.isSOZ == '0'));
        ylabel('Intercept', 'FontWeight', 'bold');

    elseif strcmp(param,"In")
        SOZ_mean(pttt) = mean(pt_tbl.In(pt_tbl.isSOZ == '1'));
        nSOZ_mean(pttt) = mean(pt_tbl.In(pt_tbl.isSOZ == '0'));
        ylabel('Intercept', 'FontWeight', 'bold');

    elseif strcmp(param,"Out")
        SOZ_mean(pttt) = mean(pt_tbl.Out(pt_tbl.isSOZ == '1'));
        nSOZ_mean(pttt) = mean(pt_tbl.Out(pt_tbl.isSOZ == '0'));
        ylabel('Intercept', 'FontWeight', 'bold');


    else
        error('arg param must be Slope, Intercept, EntropyIn, EntropyOut')
    end

end

patient_summary = table(...
    patients, SOZ_mean,nSOZ_mean, SOZ_mean-nSOZ_mean, ...
    'VariableNames',{'PatientID','SOZmean','nSOZmean','Difference'});

% sign rank test

plnSOZ = 1;
plSOZ = 2;

for i = 1:length(patients)
    % Connecting line
    plot([plnSOZ plSOZ], ...
        [patient_summary.nSOZmean(i) patient_summary.SOZmean(i)], ...
        '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1.5);

    % nSOZ point (blue)
    plot(plnSOZ, patient_summary.nSOZmean(i), 'o', ...
        'MarkerFaceColor', green, ...
        'MarkerEdgeColor', green, ...
        'MarkerSize', 10);

    % SOZ point (red)
    plot(plSOZ, patient_summary.SOZmean(i), 'o', ...
        'MarkerFaceColor', violet, ...
        'MarkerEdgeColor', violet, ...
        'MarkerSize', 10);
end

% Format plot
xlim([0.8 2.2]);
xticks([1 2]);
%yticks([.7 .8 .9 1])
%ylim([.7 1.02])
xticklabels({'nSOZ','SOZ'});
title('');

% Run Wilcoxon signed-rank test
[p,~,stats] = signrank(patient_summary.SOZmean,patient_summary.nSOZmean);
numDiff = sum((patient_summary.SOZmean - patient_summary.nSOZmean) > 0);

ymax = max([patient_summary.nSOZmean(:); patient_summary.SOZmean(:)]);
yrange = range([patient_summary.nSOZmean(:); patient_summary.SOZmean(:)]);

y_bracket = ymax + 0.05*yrange;
h = 0.05*yrange;  % bracket height

% Draw bracket

if p < 0.05 && p > 0.01
    plot([1 1 2 2], ...
        [y_bracket y_bracket+h y_bracket+h y_bracket], ...
        'k', 'LineWidth', 2);

    % Display p-value on plot
    text(1.5, y_bracket+h, '*', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 24);

elseif p < 0.01 && p > 0.001
    plot([1 1 2 2], ...
        [y_bracket y_bracket+h y_bracket+h y_bracket], ...
        'k', 'LineWidth', 2);

    % Display p-value on plot
    text(1.5, y_bracket+h, '**', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 24);

elseif p < 0.001

    plot([1 1 2 2], ...
        [y_bracket y_bracket+h y_bracket+h y_bracket], ...
        'k', 'LineWidth', 2);

    % Display p-value on plot
    text(1.5, y_bracket+h, '***', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 24);

end

ax = gca;
ax.FontSize = 24;
ax.XAxis.FontWeight = 'bold';

fprintf('%s Sign-rank p = %.4g, SOZ > NSOZ in %s of %s pts\n',param,p,...
    num2str(numDiff),num2str(length(patients)));
disp(stats);
d = SOZ_mean - nSOZ_mean;
dz = mean(d) / std(d);
bootfun = @(x) mean(x);
CI = bootci(10000,{bootfun,d});
meanDiff = mean(d);
fprintf('Mean difference = %.3f\n',meanDiff)
fprintf('95%% CI = [%.3f %.3f]\n',CI(1),CI(2))
fprintf('Cohen''dz = [%.3f]\n',dz)

out.pos = find(patient_summary.Difference >0);
out.neg = find(patient_summary.Difference <0);
end