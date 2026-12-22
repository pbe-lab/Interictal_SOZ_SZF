%% SOZ prediction models

load('test_table');

LME_table = test_table;

LME_table.isSOZ = categorical(LME_table.isSOZ);
blue   = [0 0.4470 0.7410];
orange = [0.8500 0.3250 0.0980];

numPts = size(unique(LME_table.PatientID),1);

% Model 1: Interictal Neurophys
expression = ['isSOZ ~ ',...
    'Slope_within + EntropyIn_within'];
out_neuro = runLOPO_GLMeval(test_table,expression,5,5);
mdl_neuro_scores = out_neuro.allscores;
AUC_sig = signrank(out_neuro.AUC_lopo,0.5);
fprintf('per patient AUC signrank 0.5 p = %1f\n',AUC_sig);

AUC_neuro = out_neuro.AUC_lopo;
% Sort by AUC
[~, sortIdx] = sort(out_neuro.AUC_lopo, 'descend');
neuro_auc_sorted = out_neuro.AUC_lopo(sortIdx);

% Plot
%b = bar(neuro_auc_sorted);
%b.FaceColor = 'flat';

% Labels
%xticks(1:numel(neuro_auc_sorted))
%new = 1:27;
%xticklabels(new(sortIdx))
%xtickangle(0)
%yline(0.5,'--','LineWidth',2)
%xlabel('Subject')
%ylabel('LOPO AUC')
%ax = gca;
%ax.FontSize = 24;

% plot ROC curve
fig = figure('Color','w');
tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
nexttile(1)
h1 = plot(out_neuro.roc_x, out_neuro.roc_y, 'LineWidth', 3,'Color',blue);
grid on
hold on
J = out_neuro.roc_y - out_neuro.roc_x; 
[~,idx] = max(J); % Youden Idx
plot([0 1], [0 1], 'k--')   % chance line
plot(out_neuro.roc_x(idx), out_neuro.roc_y(idx), 'bo', 'MarkerSize', 16, 'MarkerFaceColor',blue);

% Model 2: Electrode Locations
expression = 'isSOZ ~ MNI_X + MNI_Y + MNI_Z';
out_MNI = runLOPO_GLMeval(test_table,expression,5,5);
mdl_MNI_scores = out_MNI.allscores;
AUC_MNI = out_MNI.AUC_lopo;
AUC_sig = signrank(out_MNI.AUC_lopo,0.5);
fprintf('per patient AUC signrank 0.5 p = %1f\n',AUC_sig);

[auc_d, delong_p] = delong(mdl_neuro_scores,mdl_MNI_scores,out_neuro.alllabels);
neuro_AUC = auc_d(1);
MNI_AUC = auc_d(2);

h2 = plot(out_MNI.roc_x, out_MNI.roc_y, 'LineWidth', 3,'Color',orange);

J = out_MNI.roc_y - out_MNI.roc_x;
[~,idx] = max(J);

plot([0 1], [0 1], 'k--')   % chance line
plot(out_MNI.roc_x(idx), out_MNI.roc_y(idx), 'ro', 'MarkerSize', 16, 'MarkerFaceColor',orange);

xlabel('FPR_{SOZ}');
ylabel('TPR_{SOZ}');

l = legend([h1, h2], {sprintf('Interictal AUC = %.2f', neuro_AUC), ...
    sprintf('MNI AUC = %.2f', MNI_AUC)});
l.Location = 'southeast';
l.FontSize = 24;

xlim([0 1]);
ylim([0 1]);
axis square
ax = gca;
ax.FontSize = 30;

nexttile(2)
hold on
dAUC = AUC_neuro - AUC_MNI;
[~,sortIdx] = sort(dAUC,'descend');

b = bar(dAUC(sortIdx));
b.FaceColor = 'flat';

for k = 1:length(dAUC)
    if dAUC(sortIdx(k)) > 0
        b.CData(k,:) = blue;      % Neurophys better
    else
        b.CData(k,:) = orange;    % MNI better
    end
end

median_dAUC = median(dAUC);
[mdl_compre,~,signstats] = signrank(dAUC);
txt = sprintf(['Median \\DeltaAUC = %.2f\n' ...
               'Interictal > MNI: %d/%d subjects\n',...
               'Wilcoxon signed-rank: p = %.3g'],...
               median_dAUC, sum(dAUC > 0), numel(dAUC),mdl_compre);

yline(0,'k--','LineWidth',2)
xlim([0.5 numel(dAUC)+0.5])
xticks([])
xlabel('Subject')
ylabel('\Delta AUC_{SOZ} (Int. - MNI)')
ylim([-.55 1])
yticks([-0.5 0 .5 1.0])
ax = gca;
axis square
box off
ax.FontSize = 30;

fprintf('Neurophys vs. MNI DeLong p = %g\n',delong_p);
fprintf('Neurophys > MNI in %s of %s pts, signrank p = %g\n',num2str(sum(dAUC > 0)),num2str(numPts),mdl_compre);
disp(signstats)
% ---- AUPRC ----
[ap_neuro, rec_n, prec_n] = avgPrecision(out_neuro.alllabels, out_neuro.allscores);
[ap_MNI,   rec_m, prec_m] = avgPrecision(out_MNI.alllabels,   out_MNI.allscores);
prev = mean(out_neuro.alllabels);

% per-patient AP, paired comparison
apP_n = cellfun(@(y,s) avgPrecision(y,s), out_neuro.testY, out_neuro.pSOZ);
apP_m = cellfun(@(y,s) avgPrecision(y,s), out_MNI.testY,   out_MNI.pSOZ);
p_ap  = signrank(apP_n, apP_m);

fprintf('Pooled AP: interictal = %.3f, MNI = %.3f, prevalence = %.3f\n', ap_neuro, ap_MNI, prev);
fprintf('Per-patient AP median: interictal = %.3f, MNI = %.3f, signrank p = %g\n', ...
        median(apP_n,'omitnan'), median(apP_m,'omitnan'), p_ap);


% ---- Neuro model ----
nexttile(3)
hold on
h1 = plot(rec_n, prec_n, 'LineWidth', 3, 'Color', blue);
h2 = plot(rec_m, prec_m, 'LineWidth', 3, 'Color', orange);
yline(prev, 'k--', 'LineWidth', 2);
xlabel('Recall_{SOZ}');
ylabel('Precision_{SOZ}');
l = legend([h1 h2], {sprintf('Interictal AP = %.2f', ap_neuro), ...
                     sprintf('MNI AP = %.2f', ap_MNI)});
l.Location = 'northeast';  l.FontSize = 24;
xlim([-.025 1]);  ylim([0 1]);
xticks([0 .5 1])
axis square;  box off
ax = gca;  ax.FontSize = 30;

nexttile(4)
hold on
B   = [out_neuro.Coefficients, out_MNI.Coefficients];   % 27 x 5
pos = [1 2 3.5 4.5 5.5];
cols = [blue; blue; orange; orange; orange];

rng(1)
for k = 1:size(B,2)
    x = pos(k) + 0.06*randn(size(B,1),1);
    scatter(x, B(:,k), 20, 'filled', ...
        'MarkerFaceColor',[.5 .5 .5], ...
        'MarkerFaceAlpha',0.6, 'MarkerEdgeAlpha',0.6);
end

bx = boxplot(B, 'Positions', pos, 'Widths', 0.6, ...
    'Labels', {'1/f slope','H_{in}','MNI_{X}','MNI_{Y}','MNI_{Z}'}, ...
    'Symbol', '', 'Colors', cols);
set(bx, 'LineWidth', 2)
ax = gca;  ax.TickLabelInterpreter = 'tex';
yline(0, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 2)

xlim([0.3 6.2]);  ylim([-.3 0.75]);  yticks([-.25 0 .25 .5 .75])
ylabel('Model weight (z)')
box off
axis square
ax.FontSize = 26;

drawnow

ax = findall(fig,'Type','axes');
ax = flipud(ax);    % Restore left-to-right order

labels = {'A','B','C','D'};

for k = 1:4
    pos = ax(k).Position;   % [left bottom width height]

    annotation(fig,'textbox', ...
        [pos(1)-0.065, pos(2)+pos(4)-0.01, 0.03, 0.05], ...
        'String', labels{k}, ...
        'EdgeColor','none', ...
        'FontWeight','bold', ...
        'FontSize',42, ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','middle');
end