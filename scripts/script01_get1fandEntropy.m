% requires MVGC toolbox and FieldTrip

load('results_postprocessed');

%[1]Oostenveld, R., Fries, P., Maris, E., Schoffelen, JM (2011).  % FieldTrip: Open Source Software for Advanced Analysis
% of MEG, EEG, and Invasive Electrophysiological Data. Computational Intelligence and Neuroscience, Volume 2011 (2011), 
% Article ID 156869, doi:10.1155/2011/156869

%[2]Donoghue, T., Haller, M., Peterson, E. J., Varma, P., Sebastian, P., Gao, R., Noto, T., Lara, A. H., 
% Wallis, J. D., Knight, R. T., Shestyuk, A., & Voytek, B. (2020). 
% Parameterizing neural power spectra into periodic and aperiodic components.
% Nature neuroscience, 23(12), 1655–1665. https://doi.org/10.1038/s41593-020-00744-x

%[3]Barnett, L., & Seth, A. K. (2014). The MVGC multivariate Granger causality toolbox:
% a new approach to Granger-causal inference. Journal of neuroscience methods, 223, 50–68.
% https://doi.org/10.1016/j.jneumeth.2013.10.018

%[4]Khalilian-Gourtani A, Wang R, Chen X, Yu L, Dugan P, Friedman D, Doyle W, Devinsky O, Wang Y, Flinker A.
% A corollary discharge circuit in human speech.Proc Natl Acad Sci U S A. 2024 Dec 10;
% 121(50):e2404121121. doi: 10.1073/pnas.2404121121. Epub 2024 Dec 3. PMID: 39625978; PMCID: PMC11648673.

%% get 1/f slope via fieldtrip [1,2]
% Check FOOOF defaults, fit slope 1-40 Hz

rng(42)
numPts = (size(results_postprocessed.ptIDs,1));

slopes_all = cell(numPts,1);
intercepts_all = cell(numPts,1);
highgamma_all = cell(numPts,1);
gamma_all = cell(numPts,1);
beta_all = cell(numPts,1);
alpha_all = cell(numPts,1);
theta_all = cell(numPts,1);
delta_all = cell(numPts,1);

trial_length = 2;
overlap = 0.5;

ptic('starting 1/f calculation')

ft_warning on
ft_notice on

for pt = 1:numPts

    % how many channels are actually in this patient's analysis
    numChans = size(results_postprocessed.bipolarReferencedLFP{pt,1},2);

    % temporarily store the patients resting state features per channel
    %aperiodic components
    slopes = zeros(numChans,1); % 1 / f power spectrum
    intercepts = zeros(numChans,1);  % intercept / offset

    % oscillatory components
    highgamma_residual = zeros(numChans,1);
    gamma_residual = zeros(numChans,1);
    beta_residual = zeros(numChans,1);
    alpha_residual = zeros(numChans,1);
    theta_residual = zeros(numChans,1);
    delta_residual = zeros(numChans,1);

    % iterate through channels
    for chanIDX = 1:numChans
        fprintf('subject %s: fitting 1/f for %s of %s nodes \n',num2str(pt),...
            num2str(chanIDX), num2str(numChans))

        clear data

        lfp = results_postprocessed.bipolarReferencedLFP{pt,1};

        t_old = results_postprocessed.timevector{pt,1};
        t_ds = t_old(1:1:end)';
        t_ds = t_ds(1:size(lfp,1));

        % clip to 5 minutes only
        if size(t_ds,2) < 300000
            endTime = size(t_ds,2);
        else
            endTime = 300000; % in ms
        end

        data.trial{1} = lfp(1:endTime,chanIDX)';
        data.time{1}  =  t_ds(1:endTime);
        data.label{1} = 'chan';
        
        % chunk 2-second segments (gives 1Hz frequency resolution) for long/continous trials
        cfg           = [];
        cfg.showcallinfo  = 'no';
        cfg.length    = 2; % 2 % freqency resolution = 1/2^floor(log2(cfg.length*0.9))
        cfg.overlap   = 0.5;
        cfg.showcallinfo  = 'no';
        data          = ft_redefinetrial(cfg, data);
        cfg.showcallinfo  = 'no';

        % compute the fractal and original spectra
        cfg               = [];
        cfg.showcallinfo  = 'no';
        cfg.taper         = 'hanning';
        cfg.tapsmofrq     = 1;
        cfg.pad           = 5;
        cfg.method        = 'mtmfft';
        cfg.output        = 'fooof_aperiodic';
        cfg.showcallinfo  = 'no';
        fractal = ft_freqanalysis(cfg, data);
        cfg.showcallinfo  = 'no';
        cfg.output        = 'pow';
        cfg.showcallinfo  = 'no';
        original = ft_freqanalysis(cfg, data);

        % subtract the fractal component from the power spectrum
        cfg               = [];
        cfg.showcallinfo  = 'no';
        cfg.parameter     = 'powspctrm';
        cfg.operation     = 'x2-x1';
        oscillatory = ft_math(cfg, fractal, original);

        osc_logratio = log10(original.powspctrm ./ fractal.powspctrm);

        highgammaidx = oscillatory.freq > 80 & oscillatory.freq <= 150;
        highgamma_residual(chanIDX) = mean(osc_logratio(highgammaidx));

        gammaidx = oscillatory.freq > 30 & oscillatory.freq <= 80;
        gamma_residual(chanIDX) = mean(osc_logratio(gammaidx));

        betaidx = oscillatory.freq > 12 & oscillatory.freq <= 30;
        beta_residual(chanIDX) = mean(osc_logratio(betaidx));

        alphaidx = oscillatory.freq > 8 & oscillatory.freq <= 12;
        alpha_residual(chanIDX) = mean(osc_logratio(alphaidx));

        thetaidx = oscillatory.freq > 4 & oscillatory.freq <= 8;
        theta_residual(chanIDX) = mean(osc_logratio(thetaidx));

        deltaidx = oscillatory.freq > 1 & oscillatory.freq < 4;
        delta_residual(chanIDX) = mean(osc_logratio(deltaidx));

        p = polyfit(log10((fractal.freq(2:end))),log10((fractal.powspctrm(2:end))),1);

        slopes(chanIDX) = p(1);
        intercepts(chanIDX) = p(2);

        %store this pt's 1/f features per contact
        slopes_all{pt} = slopes;
        intercepts_all{pt} = intercepts;

        %store this pt's oscillatory features per contact
        alpha_all{pt} = alpha_residual;
        beta_all{pt} = beta_residual;
        delta_all{pt} = delta_residual;
        theta_all{pt} = theta_residual;
        gamma_all{pt} = gamma_residual;
        highgamma_all{pt} = highgamma_residual;

    end
end
ptoc(' done with 1/f . . . ')

%% build MVARs w/ stability checks [3]

MVARs_all = cell(numPts,1);
SIGs_all = cell(numPts,1);

ptic('starting connectivity\n')

for pt = 1:numPts

    if size(results_postprocessed.bipolar_DS{pt,1},3) > 5
        MVAR_trials_include = 5;
    else
        MVAR_est_end = size(results_postprocessed.bipolar_DS{pt,1},3);
    end

    regmode   = 'LWR'; 
    ptic(sprintf('\n*** tsdata_to_var...  '));

    [A,SIG,E] = tsdata_to_var(results_postprocessed.bipolar_DS{pt,1}(:,:,1:MVAR_trials_include),20,regmode);

    assert(~isbad(A),'VAR estimation failed - bailing out');
    ptoc;

    % Report information on the estimated VAR, and check for errors.
    info = var_info(A,SIG);
    assert(~info.error,'VAR error(s) found - bailing out');

    MVARs_all{pt} = A;
    SIGs_all{pt} = SIG;

end

%% cwPDC and Entropy [4]
APDC = cell(numPts,1);
PDC = cell(numPts,1);

for pt = 1:numPts
    [PDC{pt},APDC{pt}] = get_MVAR_PDC_pbel(-MVARs_all{pt},100,SIGs_all{pt},5,200,true);
    % mode 1 = classic PDC
    % mode 5 = innovation covariance normalization (cwPDC)
end

eps = 1e-12;
feat = struct();
for pt = 1:numPts

    A = sum(APDC{pt},3);
    n = size(A,1);
    epsv = 1e-12;

    % Entropy 
    Hmax = log(n);
    P_in = A ./ (sum(A,2) + epsv);
    H_in = (-sum(P_in .* log(P_in + epsv),2)) ./ Hmax;
    P_out = A ./ (sum(A,1) + epsv);
    H_out = (-sum(P_out .* log(P_out + epsv),1)') ./ Hmax;

    In  = sum(A,2);
    Out = sum(A,1)';
    NetFlow = Out - In;

    feat(pt).In = In;
    feat(pt).Out = Out;
    feat(pt).NetFlow = NetFlow;
    feat(pt).H_in = H_in;
    feat(pt).H_out = H_out;

end
%%
save('feat','feat')
save('slopes_all','slopes_all')
save('APDC','APDC')