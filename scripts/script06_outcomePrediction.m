%% Predict sz freedom

load('X_patient_Z'); 
load('X_MNI');

Y_patient = results_postprocessed.Outcomes;
incl_pts = results_postprocessed.pts_to_include;
Y = Y_patient(incl_pts);
X = X_patient_Z(incl_pts,:);
nPts = size(Y,1);
rng(211,'twister')
lambda = 1e-2;

% Mdl 1: Neurophys
scores_PDC = [];
nPCs_count = [];

nFeatures = size(X,2);

full_feature_weights_all = nan(nFeatures,nPts);

for p = 1:nPts

    testIdx = false(nPts,1);
    testIdx(p) = true;
    trainIdx = ~testIdx;

    Xtrain = X(trainIdx,:);
    Ytrain = Y(trainIdx);

    Xtest  = X(testIdx,:);

    % --- z-score within fold ---
    mu = mean(Xtrain,1);
    sig = std(Xtrain,[],1);
    sig(sig == 0) = 1;

    XtrainZ = (Xtrain - mu) ./ sig;
    XtestZ  = (Xtest  - mu) ./ sig;

    % --- model ---
    mdl = fitclinear(XtrainZ, Ytrain, ...
        'Learner','logistic', ...
       'Regularization','ridge','lambda',lambda);
    idx1 = find(mdl.ClassNames ==1);
    [~,scores] = predict(mdl, XtestZ);
     %model consistently predicted not szf > szf, so post hoc:
    scores_PDC(p) = 1 - scores(idx1);

    full_feature_weights_all(:,p) =  mdl.Beta;
end

% LOPO AUC
[roc_PDC_x,roc_PDC_y,~,AUC_LOPO_PDC] = perfcurve(Y, scores_PDC, 1);
fprintf('LOPO pooled AUC full = %.3f\n', AUC_LOPO_PDC);

% Original AUC
[~,~,~,AUC] = perfcurve(Y, scores_PDC, 1);

% Number of bootstrap samples
nBoot = 10000;
n = numel(Y);

AUC_boot = nan(nBoot,1);

rng(211,"twister");

parfor b = 1:nBoot

    % Bootstrap sample indices
    idx = randsample(n, n, true);

    % Resampled data
    Y_boot = Y(idx);
    scores_boot = scores_PDC(idx);

    % Compute AUC
    try
        [~,~,~,AUC_boot(b)] = perfcurve(Y_boot, scores_boot, 1);
    catch
        % This can happen if the bootstrap sample contains only one class
        AUC_boot(b) = NaN;
    end

end
% Remove invalid bootstrap samples
AUC_boot = AUC_boot(~isnan(AUC_boot));

% 95% percentile confidence interval
CI_PDC = prctile(AUC_boot,[2.5 97.5]);

fprintf('Full AUC = %.3f\n', AUC);
fprintf('95%% CI = [%.3f, %.3f]\n', CI_PDC(1), CI_PDC(2));
save('CI_PDC','CI_PDC');
save('full_feature_weights_all','full_feature_weights_all');

%% Mdl 2: MNI
X = X_MNI(incl_pts,:);
Y = Y_patient(incl_pts);
nPts = size(Y,1);
scores_MNI = [];

for p = 1:nPts

    testIdx = false(nPts,1);
    testIdx(p) = true;
    trainIdx = ~testIdx;

    Xtrain = X(trainIdx,:);
    Ytrain = Y(trainIdx);

    Xtest  = X(testIdx,:);

    % --- z-score within fold ---
    mu = mean(Xtrain,1);
    sig = std(Xtrain,[],1);
    sig(sig == 0) = 1;

    XtrainZ = (Xtrain - mu) ./ sig;
    XtestZ  = (Xtest  - mu) ./ sig;
    
    % --- model ---
    mdl = fitclinear(XtrainZ, Ytrain, ...
        'Learner','logistic', ...
       'Regularization','ridge','lambda',lambda);

    idx1 = find(mdl.ClassNames == 1);
    [~,scores] = predict(mdl, XtestZ);
    scores_MNI(p) = 1 - scores(idx1);
end

% LOPO AUC
[roc_MNI_x,roc_MNI_y,~,AUC_LOPO_MNI] = perfcurve(Y, scores_MNI, 1);
fprintf('LOPO pooled AUC MNI = %.3f\n', AUC_LOPO_MNI);

% Original AUC
[~,~,~,AUC] = perfcurve(Y, scores_MNI, 1);

% Number of bootstrap samples
nBoot = 10000;
n = numel(Y);

AUC_boot = nan(nBoot,1);

rng(211,"twister");

parfor b = 1:nBoot

    % Bootstrap sample indices
    idx = randsample(n, n, true);

    % Resampled data
    Y_boot = Y(idx);
    scores_boot = scores_MNI(idx);

    % Compute AUC
    try
        [~,~,~,AUC_boot(b)] = perfcurve(Y_boot, scores_boot, 1);
    catch
        % This can happen if the bootstrap sample contains only one class
        AUC_boot(b) = NaN;
    end

end

% Remove invalid bootstrap samples
AUC_boot = AUC_boot(~isnan(AUC_boot));

% 95% percentile confidence interval
CI_MNI = prctile(AUC_boot,[2.5 97.5]);

fprintf('MNI AUC = %.3f\n', AUC);
fprintf('95%% CI = [%.3f, %.3f]\n', CI_MNI(1), CI_MNI(2));
save('CI_MNI','CI_MNI');

%% Mdl 3: Reduced PDC
X = X_patient_Z(incl_pts,[1,14,15]); %features included: delta1/f, deltaHout, deltaHin
Y = Y_patient(incl_pts);
nPts = size(Y,1);
scores_red = [];

for p = 1:nPts

    testIdx = false(nPts,1);
    testIdx(p) = true;
    trainIdx = ~testIdx;

    Xtrain = X(trainIdx,:);
    Ytrain = Y(trainIdx);

    Xtest  = X(testIdx,:);

    % --- z-score within fold ---
    mu = mean(Xtrain,1);
    sig = std(Xtrain,[],1);
    sig(sig == 0) = 1;

    XtrainZ = (Xtrain - mu) ./ sig;
    XtestZ  = (Xtest  - mu) ./ sig;
    
    % --- model ---
    mdl = fitclinear(XtrainZ, Ytrain, ...
        'Learner','logistic', ...
       'Regularization','ridge','lambda',lambda);

    idx1 = find(mdl.ClassNames == 1);
    [~,scores] = predict(mdl, XtestZ);
    scores_red(p) = 1 - scores(idx1);
    red_feature_weights_all(:,p) =  mdl.Beta;
end

% LOPO AUC
[roc_red_x,roc_red_y,~,AUC_LOPO_red] = perfcurve(Y, scores_red, 1);
fprintf('LOPO pooled AUC Red = %.3f\n', AUC_LOPO_red);

% Original AUC
[~,~,~,AUC] = perfcurve(Y, scores_red, 1);

% Number of bootstrap samples
nBoot = 10000;
n = numel(Y);

AUC_boot = nan(nBoot,1);

rng(211,"twister");

parfor b = 1:nBoot

    % Bootstrap sample indices
    idx = randsample(n, n, true);

    % Resampled data
    Y_boot = Y(idx);
    scores_boot = scores_red(idx);

    % Compute AUC
    try
        [~,~,~,AUC_boot(b)] = perfcurve(Y_boot, scores_boot, 1);
    catch
        % This can happen if the bootstrap sample contains only one class
        AUC_boot(b) = NaN;
    end

end

% Remove invalid bootstrap samples
AUC_boot = AUC_boot(~isnan(AUC_boot));

% 95% percentile confidence interval
CI_red = prctile(AUC_boot,[2.5 97.5]);

fprintf('MNI AUC = %.3f\n', AUC);
fprintf('95%% CI = [%.3f, %.3f]\n', CI_red(1), CI_red(2));
save('CI_red','CI_red');
save('red_feature_weights_all','red_feature_weights_all');
%% Permutation tests

% model 1: neurophys features

Y = Y_patient(incl_pts); % those with operations and 12mo outcome
X = X_patient_Z(incl_pts,:);
nPts = size(Y,1);
nPerm = 10000;
AUC_perm_PDC = nan(nPerm,1);

parfor b = 1:nPerm

    Yperm = Y(randperm(nPts));
    score_perm = nan(nPts,1);
    fprintf("b=%d, unique Yperm=%d\n", b, numel(unique(Yperm)));
    
    for p = 1:nPts

        testIdx = false(nPts,1);
        testIdx(p) = true;
        trainIdx = ~testIdx;

        Xtrain = X(trainIdx,:);
        Ytrain = Yperm(trainIdx);

        Xtest = X(testIdx,:);

        % --- z-score within fold ---
        mu = mean(Xtrain,1);
        sig = std(Xtrain,[],1);
        sig(sig == 0) = 1;

        XtrainZ = (Xtrain - mu) ./ sig;
        XtestZ  = (Xtest  - mu) ./ sig;

        % --- model ---
       mdl = fitclinear(XtrainZ, Ytrain, ...
            'Learner','logistic', ...
            'Regularization','ridge','lambda',lambda);

       idx1 = find(mdl.ClassNames ==1);
       [~,scores] = predict(mdl, XtestZ);
       score_perm(p) = 1 - scores(idx1); % <such that P Y(1) > P Y(0) corresponds to ranking szfree > szunfree
    end

    % permutation AUC
    [~,~,~,AUC_perm_PDC(b)] = perfcurve(Yperm, score_perm, 1);
end

% Model 1 significance test
p_perm_PDC = (sum(AUC_perm_PDC >= AUC_LOPO_PDC) + 1) / (nPerm + 1);
fprintf('Observed AUC = %.3f\n', AUC_LOPO_PDC);
fprintf('Permutation p = %.4f\n', p_perm_PDC);

save('AUC_LOPO_PDC','AUC_LOPO_PDC');
save('AUC_perm_PDC','AUC_perm_PDC');
save('p_perm_PDC','p_perm_PDC');
save('roc_PDC_x','roc_PDC_x');
save('roc_PDC_y','roc_PDC_y');
save('scores_PDC','scores_PDC');
%%
% Permutation test: model 2
AUC_perm_MNI = nan(nPerm,1);

parfor b = 1:nPerm

    Yperm = Y(randperm(nPts));
    score_perm = nan(nPts,1);
    fprintf("b=%d, unique Yperm=%d\n", b, numel(unique(Yperm)));
    
    for p = 1:nPts

        testIdx = false(nPts,1);
        testIdx(p) = true;
        trainIdx = ~testIdx;

        Xtrain = X_MNI(trainIdx,:);
        Ytrain = Yperm(trainIdx);

        Xtest = X_MNI(testIdx,:);

        % --- z-score within fold ---
        mu = mean(Xtrain,1);
        sig = std(Xtrain,[],1);
        sig(sig == 0) = 1;

        XtrainZ = (Xtrain - mu) ./ sig;
        XtestZ  = (Xtest  - mu) ./ sig;

        % --- model ---
       mdl = fitclinear(XtrainZ, Ytrain, ...
            'Learner','logistic', ...
            'Regularization','ridge','lambda',lambda);

       idx1 = find(mdl.ClassNames ==1);
       [~,scores] = predict(mdl, XtestZ);
       score_perm(p) = 1 - scores(idx1);  
        
    end

    % permutation AUC
    [~,~,~,AUC_perm_MNI(b)] = perfcurve(Yperm, score_perm, 1);
end

% significance test
p_perm_MNI = (sum(AUC_perm_MNI >= (AUC_LOPO_MNI)) + 1) / (nPerm + 1);
fprintf('Observed AUC = %.3f\n', AUC_LOPO_MNI);
fprintf('Permutation p = %.4f\n', p_perm_MNI);


save('AUC_LOPO_MNI','AUC_LOPO_MNI');
save('AUC_perm_MNI','AUC_perm_MNI');
save('p_perm_MNI','p_perm_MNI');
save('roc_MNI_x','roc_MNI_x');
save('roc_MNI_y','roc_MNI_y');
save('scores_MNI','scores_MNI');
save('Y','Y');

%% Permutation test: model 3
AUC_perm_red = nan(nPerm,1);
X = X_patient_Z(pts_to_include,[1,14,15]);
parfor b = 1:nPerm

    Yperm = Y(randperm(nPts));
    score_perm = nan(nPts,1);
    fprintf("b=%d, unique Yperm=%d\n", b, numel(unique(Yperm)));
    
    for p = 1:nPts

        testIdx = false(nPts,1);
        testIdx(p) = true;
        trainIdx = ~testIdx;

        Xtrain = X(trainIdx,:);
        Ytrain = Yperm(trainIdx);

        Xtest = X(testIdx,:);

        % --- z-score within fold ---
        mu = mean(Xtrain,1);
        sig = std(Xtrain,[],1);
        sig(sig == 0) = 1;

        XtrainZ = (Xtrain - mu) ./ sig;
        XtestZ  = (Xtest  - mu) ./ sig;

        % --- model ---
       mdl = fitclinear(XtrainZ, Ytrain, ...
            'Learner','logistic', ...
            'Regularization','ridge','lambda',lambda);

       idx1 = find(mdl.ClassNames ==1);
       [~,scores] = predict(mdl, XtestZ);
       score_perm(p) = 1 - scores(idx1);  
        
    end

    % permutation AUC
    [~,~,~,AUC_perm_red(b)] = perfcurve(Yperm, score_perm, 1);
end

% significance test
p_perm_red = (sum(AUC_perm_red >= (AUC_LOPO_red)) + 1) / (nPerm + 1);
fprintf('Observed AUC = %.3f\n', AUC_LOPO_red);
fprintf('Permutation p = %.4f\n', p_perm_red);

save('Y','Y'); %for delong's
save('AUC_LOPO_red','AUC_LOPO_red');
save('AUC_perm_red','AUC_perm_red');
save('p_perm_red','p_perm_red');
save('roc_red_x','roc_red_x');
save('roc_red_y','roc_red_y');
save('scores_red','scores_red');