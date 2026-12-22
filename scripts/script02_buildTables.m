% run get_1f_and_Entropy first

load('slopes_all')
load('feat')
load('APDC')
%% build LME 
numPts = numel(results_postprocessed.ptIDs);
ptID = results_postprocessed.ptIDs;
nElecs = cellfun(@numel,labels_final);
ptExpanded = repelem(ptID,nElecs);
PatientID = ptExpanded;
age_centered = results_postprocessed.age - mean(results_postprocessed.age);
Age = repelem(results_postprocessed.age(:),nElecs);
AgeCentered = repelem(age_centered(:),nElecs);
Electrode = string(vertcat(results_postprocessed.labels_final{:}));
CorticalDiv = categorical(vertcat(results_postprocessed.ptCortex{:}));
Slope = vertcat(slopes_all{:});
MNI_all = vertcat(results_postprocessed.MNI{:});

test_table = table();
test_table.PatientID = categorical(PatientID)';
test_table.Electrode = Electrode;
test_table.isSOZ = results_postprocessed.isSOZ;
test_table.CorticalDiv = categorical(CorticalDiv);
test_table.isSOZ = categorical(test_table.isSOZ);
test_table.Age = Age;
test_table.AgeCentered = AgeCentered;
test_table.Slope = Slope;
test_table.Intercept = vertcat(intercepts_all{:});
test_table.MNI_X = MNI_all(:,1);
test_table.MNI_Y = MNI_all(:,2);
test_table.MNI_Z = MNI_all(:,3);

meanSlope_byPatient = grpstats(test_table.Slope, test_table.PatientID, 'mean');
test_table.Slope_between = meanSlope_byPatient(test_table.PatientID);
test_table.Slope_within = test_table.Slope - test_table.Slope_between;

sigma = 15; % mm
density_pt = cell(numPts,1);

for pt = 1:numPts

    xyz = results_postprocessed.MNI{pt};  % NElecs x 3
    N = size(xyz,1);

    % Pairwise Euclidean distances
    D = pdist2(xyz, xyz);

    % Ignore self
    D(1:N+1:end) = Inf;

    % Gaussian kernel density
    K = exp(-(D.^2)/(2*sigma^2));
    K(isinf(D)) = 0;

    % Density at each electrode
    density_pt{pt} = sum(K,2);

end

test_table.Density = vertcat(density_pt{:});
test_table.In = (vertcat(feat(:).In));
test_table.Out = (vertcat(feat(:).Out));
test_table.EntropyIn = (vertcat(feat(:).H_in));
test_table.EntropyOut = (vertcat(feat(:).H_out));

meanEntropyIn_byPatient = grpstats(test_table.EntropyIn, test_table.PatientID, 'mean');
test_table.EntropyIn_between = meanEntropyIn_byPatient(test_table.PatientID);
test_table.EntropyIn_within = test_table.EntropyIn - test_table.EntropyIn_between;

meanEntropyOut_byPatient = grpstats(test_table.EntropyOut, test_table.PatientID, 'mean');
test_table.EntropyOut_between = meanEntropyOut_byPatient(test_table.PatientID);
test_table.EntropyOut_within = test_table.EntropyOut - test_table.EntropyOut_between;

%% patient level stats for outcome pred.

pts_to_include = results_postprocessed.pts_to_include; %those for which outcomes were available

% Neurophys features
for pt = pts_to_include

    pid_soz = test_table.PatientID == categorical(results_postprocessed.ptIDs(pt)) & test_table.isSOZ == '1';
    if pid_soz <  1
        error('No SOZ electrodes; double check assignment')
    end
    pid_nsoz = test_table.PatientID == categorical(results_postprocessed.ptIDs(pt)) & test_table.isSOZ == '0';
    
    A = APDC{pt};

    SOZ = results_postprocessed.thisPt_SOZidx{pt};
    nSOZ = ~SOZ;

    nNodes = size(A,1);
    nFreq = size(A,3);

    in  = nan(nFreq,1);
    out = nan(nFreq,1);

    in_std  = nan(nFreq,1);
    out_std = nan(nFreq,1);

    in_max  = nan(nFreq,1);
    out_max = nan(nFreq,1);

    soz_in = nan(nFreq,1);
    nsoz_in = nan(nFreq,1);

    num_soz = sum(SOZ);
    num_nsoz = sum(nSOZ);

    % avoid div by zero
    if num_soz > 1
        denom_soz = num_soz * (num_soz);
    else
        denom_soz = 1;
    end

    if num_nsoz > 1
        denom_nsoz = num_nsoz * (num_nsoz);
    else
        denom_nsoz = 1;
    end

    denom_cross = num_soz * num_nsoz;

    for f = 1:nFreq

        tmp = A(:,:,f);
          
        in(f)  = sum(tmp(nSOZ, SOZ), 'all') / denom_cross;
        out(f) = sum(tmp(SOZ, nSOZ), 'all') / denom_cross;

        soz_in(f)  = sum(tmp(SOZ, SOZ), 'all') / denom_soz;
        nsoz_in(f) = sum(tmp(nSOZ, nSOZ), 'all') / denom_nsoz;

        vals_in  = tmp(nSOZ, SOZ);
        vals_out = tmp(SOZ, nSOZ);

        in_std(f)  = std(vals_in(:), 'omitnan');
        out_std(f) = std(vals_out(:), 'omitnan');

        in_max(f)  = max(vals_in(:), [], 'omitnan');
        out_max(f) = max(vals_out(:), [], 'omitnan');

    end
    
    slopein = mean(test_table.Slope(pid_soz));
    slopeout = mean(test_table.Slope(pid_nsoz));

    slopediff = slopein - slopeout; 

    entropyOutDiff = mean(test_table.EntropyOut(pid_soz)) ...
                   - mean(test_table.EntropyOut(pid_nsoz));

    entropyInDiff = mean(test_table.EntropyIn(pid_soz)) ...
                  - mean(test_table.EntropyIn(pid_nsoz));


    % ---- frequency-level summaries ----
    feat = [
        slopediff,...
        mean(in),  std(in),  max(in), ...
        mean(out), std(out), max(out), ...
        mean(in_std), mean(out_std), ...
        mean(in_max), mean(out_max), ...
        mean(soz_in), mean(nsoz_in),...
        entropyOutDiff,entropyInDiff
        ];

    X_patient_Z(pt,:) = feat;

end
% MNI features
for pt = pts_to_include

    SOZ = results_postprocessed.thisPt_SOZidx{pt,1};

    feat = [

    mean(results_postprocessed.MNI{pt,1}(SOZ,1)),...
    std(results_postprocessed.MNI{pt,1}(SOZ,1)),...
    mean(results_postprocessed.MNI{pt,1}(SOZ,2)),...
    std(results_postprocessed.MNI{pt,1}(SOZ,2)),...
    mean(results_postprocessed.MNI{pt,1}(SOZ,3)),...
    std(results_postprocessed.MNI{pt,1}(SOZ,3)),...

    ];

    X_MNI(pt,:) = feat;

end
%%
save('X_MNI','X_MNI')
save('X_patient_Z','X_patient_Z')
save('test_table','test_table')
