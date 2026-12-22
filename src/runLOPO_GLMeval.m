function out = runLOPO_GLMeval(lmetable, expression, K, pct)

%RUNLOPO_GLMEVAL Leave-one-patient-out evaluation of a GLM.
%
%   out = runLOPO_GLMeval(lmetable, expression, K, pct)
%
%   Inputs
%     lmetable   - table from script02_buildTables (one row per node);
%     expression - Wilkinson-notation model formula, e.g. 'Outcomes ~ slope + entropy'
%     K          - top K contacts for enrichment
%     pct        - top % contacts for enrichment
%
%   Output (struct `out`)
%
%   Performance
%     AUC_lopo       - AUC for each held-out patient [N pts x 1]
%     AUC_pooled     - AUC from held-out scores pooled across all patients
%     roc_x, roc_y   - ROC curve coordinates for the pooled scores
%                      (false / true positive rate)
%
%   Top-ranked node metrics (nodes ranked by predicted SOZ score)
%     precisionAtK   - fraction of the top K nodes that are SOZ
%     recallAtK      - fraction of all SOZ nodes captured in the top K
%     enrichmentAtK  - precisionAtK relative to the SOZ base rate
%     precisionPct   - fraction of the top `pct` percent of nodes that are SOZ
%     enrichmentPct  - precisionPct relative to the SOZ base rate
%
%   Held-out predictions
%     allscores      - predicted SOZ scores for held-out nodes,
%                      concatenated across patients [total nodes x 1]
%     alllabels      - true SOZ labels matching allscores [total nodes x 1]
%   
%   Model
%     Coefficients   - GLM coefficients from each leave-one-patient-out fit
%                      [N folds x N predictors]
%     CoeffNames     - predictor names for the columns of Coefficients
%                      (intercept excluded)

numPts = numel(unique(lmetable.PatientID));
all_scores = [];
all_labels = [];

AUC_lopo = nan(numPts,1);

precisionAtK = nan(numPts,1);
recallAtK    = nan(numPts,1);
enrichmentAtK = nan(numPts,1);

precisionPct = nan(numPts,1);
enrichmentPct = nan(numPts,1);

pSOZ = cell(numPts,1);
testY = cell(numPts,1);
labels_store = cell(numPts,1);

rhs = char(strtrim(extractAfter(expression, "~")));
% Extract all identifiers
vars = unique(regexp(rhs, '\<[A-Za-z]\w*\>', 'match'), 'stable');

numVars = numel(vars);

foldBetas = zeros(numPts,numVars);

FP_idx = cell(numPts,1);
FP_contacts = cell(numPts,1);
FP_scores = cell(numPts,1);

for p = 1:numPts

    test_patient = unique(lmetable.PatientID);
    test_patient = test_patient(p);

    %--------------------------
    % split
    %--------------------------
    train_tbl = lmetable(lmetable.PatientID ~= test_patient,:);
    test_tbl  = lmetable(lmetable.PatientID == test_patient,:);


    % =========================
    % FOLD-WISE STANDARDIZATION
    % =========================
    

    Xtrain = train_tbl{:, vars};
    Xtest  = test_tbl{:, vars};

    % compute training statistics ONLY
    mu = mean(Xtrain, 1);
    sd = std(Xtrain, [], 1) + eps;   % eps prevents divide-by-zero

    % z-score using training stats
    XtrainZ = (Xtrain - mu) ./ sd;
    XtestZ  = (Xtest  - mu) ./ sd;

    % convert back to tables (required for fitglm syntax)
    trainZ_tbl = array2table(XtrainZ, 'VariableNames', vars);
    testZ_tbl  = array2table(XtestZ,  'VariableNames', vars);

    % reattach labels (needed for fitglm)
    trainZ_tbl.isSOZ = train_tbl.isSOZ;
    testZ_tbl.isSOZ = test_tbl.isSOZ;

    % preserve weights
    trainZ_tbl.Properties.VariableNames = trainZ_tbl.Properties.VariableNames;

    yTrain = double(train_tbl.isSOZ) - 1;
    yTest  = double(test_tbl.isSOZ) - 1;


    n_pos = sum(yTrain==1);
    n_neg = sum(yTrain==0);

    weights = ones(height(train_tbl),1);
    weights(yTrain==1) = n_neg/(n_pos+n_neg);
    weights(yTrain==0) = n_pos/(n_pos+n_neg);


    % fit model

    mdl = fitglm(trainZ_tbl, expression, ...
        'Distribution','binomial', ...
        'Link','logit', ...
        'Weights',weights);


    % predict

    scores = predict(mdl, testZ_tbl);

    if strcmp(expression,'isSOZ ~ Slope + EntropyIn + EntropyOut')
        scores = scores;   
    elseif strcmp(expression,'isSOZ ~ MNI_X + MNI_Y + MNI_Z')
        scores = 1 - scores;   %MNI pooled performance consistently ranked nonSOZ over SOZ; 
        % its scores are reversed post-hoc as described in Methods
    else
        scores = scores;
    end

    pSOZ{p} = scores;
    testY{p} = yTest;

    [~,~,~,AUC_lopo(p)] = perfcurve(yTest,scores, 1);
    all_scores = [all_scores; scores];
    all_labels = [all_labels; yTest];

    % ranking metrics
    [~,ord] = sort(scores,'descend');

    Kp = min(K, numel(scores));
    topK = ord(1:Kp);

    TP = sum(yTest(topK)==1);
    precisionAtK(p) = TP / Kp;
    recallAtK(p)    = TP / max(sum(yTest==1),1);
    enrichmentAtK(p)= precisionAtK(p) / max(mean(yTest),eps);


    % top percentile

    nKeep = max(1, round(pct/100 * numel(scores)));
    topPct = ord(1:nKeep);
    precisionPct(p) = mean(yTest(topPct));
    enrichmentPct(p)= precisionPct(p) / max(mean(yTest),eps);

    foldBetas(p,:) = mdl.Coefficients.Estimate(2:end); %remove int.
 
end

% pooled AUC
[roc_x,roc_y,~,AUC_pooled] = perfcurve(all_labels, all_scores, 1);

% outputs
out = struct();

out.AUC_lopo = AUC_lopo;
out.AUC_pooled = AUC_pooled;
out.roc_x = roc_x;
out.roc_y = roc_y;

out.precisionAtK = precisionAtK;
out.recallAtK = recallAtK;
out.enrichmentAtK = enrichmentAtK;

out.precisionPct = precisionPct;
out.enrichmentPct = enrichmentPct;

out.allscores = all_scores;
out.alllabels = all_labels;
out.pSOZ = pSOZ;
out.labels = labels_store;
out.testY = testY;

out.expression = expression;
out.K = K;
out.pct = pct;

out.Coefficients = foldBetas;
out.CoeffNames = mdl.CoefficientNames(2:end);

fprintf('\n===== LOPO RESULTS =====\n');
fprintf('Mdl: %s\n', expression);
fprintf('Pooled AUC = %.3f\n', out.AUC_pooled);
fprintf('Mean LOPO AUC = %.3f\n', mean(out.AUC_lopo,'omitnan'));
fprintf('Median LOPO AUC = %.3f\n', median(out.AUC_lopo,'omitnan'));

fprintf('\nPrecision@%dK = %.3f\n', K,mean(out.precisionAtK,'omitnan'));
fprintf('Recall@%dK = %.3f\n', K,mean(out.recallAtK,'omitnan'));
fprintf('Enrichment@%dK = %.2fx\n', K,mean(out.enrichmentAtK,'omitnan'));

fprintf('\nTop%d%% Precision = %.3f\n', pct,mean(out.precisionPct,'omitnan'));
fprintf('Top%d%% Enrichment = %.2fx\n', pct,mean(out.enrichmentPct,'omitnan'));

end