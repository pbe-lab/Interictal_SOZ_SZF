function [PDC, APDC] = get_MVAR_PDC_pbel(A, nf, Q, mode, Fs, flag_verbose,varargin)

% adapted from
% Khalilian-Gourtani A, Wang R, Chen X, Yu L, Dugan P, Friedman D, Doyle W, Devinsky O, Wang Y, Flinker A. 
% A corollary discharge circuit in human speech. Proc Natl Acad Sci U S A. 2024 Dec 10; 121(50):e2404121121. 
% doi: 10.1073/pnas.2404121121. Epub 2024 Dec 3. PMID: 39625978; PMCID: PMC11648673.

	% A is the size nd x nd x p x ns
	% nd: number of nodes
	% p : model order
	% ns: number of shift windows (1 for a single MVAR)

	[nd,~,p,ns] = size(A);

	freqs = linspace(0,Fs/2,nf);
	APDC = zeros(nd,nd,nf,ns);
	Hf_temp = zeros(nd,nd,nf);

	if flag_verbose; disp('Computing PDC:  '); end
	for s = 1:ns
		for f = 1:nf
			if mode==4
				if isempty(Q)
					[APDC(:,:,f,s),Hf_temp(:,:,f)] = pdc(A(:,:,:,s),...
																  eye(nd,nd),...
																  freqs(f),...
																  1/Fs, mode);
				else
					[APDC(:,:,f,s),Hf_temp(:,:,f)] = pdc(A(:,:,:,s),...
																  Q(:,:,s),...
																  freqs(f),...
																  1/Fs, mode);
				end
			else
				if mode==5 || mode==7
					if isempty(Q); 
						error('Q cannot be empty for mode=5 or 7!');
					else
						APDC(:,:,f,s) = pdc(A(:,:,:,s),...
													 Q(:,:,s),...
													 freqs(f),...
													 1/Fs, mode);

					end
				else
					APDC(:,:,f,s) = pdc(A(:,:,:,s),...
												 eye(nd,nd),...
												 freqs(f),...
												 1/Fs, mode);
				end
			end
		end	
		if mode==4
			DENTemp = (abs(APDC(:,:,:,s)).^2) .* (abs(Hf_temp).^2);
			APDC(:,:,:,s) = (abs(APDC(:,:,:,s)).*abs(Hf_temp))./(sum(DENTemp,'all')); 
		end
		if flag_verbose; disp((s/ns*100)); end
	end
	% Frequency band indices

	idx_theta = freqs >= 4  & freqs < 8;
	idx_alpha = freqs >= 8  & freqs < 13;
	idx_beta  = freqs >= 13 & freqs < 30;
	idx_gamma = freqs >= 50 & freqs < 100;

    idx_low = freqs > 0 & freqs <= 30;
    idx_high = freqs > 30 & freqs <= Fs/2;

	% Broadband

	PDC.broadband = squeeze(mean(APDC,3));

	% Band-specific PDC

	PDC.theta = squeeze(mean(APDC(:,:,idx_theta,:),3));
	PDC.alpha = squeeze(mean(APDC(:,:,idx_alpha,:),3));
	PDC.beta  = squeeze(mean(APDC(:,:,idx_beta,:),3));
	PDC.gamma = squeeze(mean(APDC(:,:,idx_gamma,:),3));

    PDC.low  = squeeze(mean(APDC(:,:,idx_low,:),3));
	PDC.high = squeeze(mean(APDC(:,:,idx_high,:),3));

	% Remove self-connections from all fields

	fields = fieldnames(PDC);

	for f = 1:length(fields)

		tmp = PDC.(fields{f});

		diaginds = [];

		for i = 1:size(tmp,3)
			diaginds = [diaginds, ...
				[1:size(tmp,1)+1:size(tmp,1).^2] ...
				+ (size(tmp,1).^2*(i-1))];
		end

		tmp(diaginds) = 0;

		PDC.(fields{f}) = tmp;
	end

	if flag_verbose
		disp('done.');
    end

epsv = 1e-12;

Strength_in  = squeeze(sum(APDC,2,'omitnan'));  % node x freq x ns
Strength_out = squeeze(sum(APDC,1,'omitnan'));

Strength_in_f  = squeeze(sum(Strength_in,2,'omitnan'));   % node x ns
Strength_out_f = squeeze(sum(Strength_out,2,'omitnan'));


SSI = (Strength_out_f - Strength_in_f) ./ ...
      (Strength_out_f + Strength_in_f + epsv);

TotalStrength = Strength_in_f + Strength_out_f;

SSI_f = (Strength_out - Strength_in) ./ ...
        (Strength_out + Strength_in + epsv);

PDC.SSI = SSI;
PDC.SSI_f = SSI_f;
PDC.TotalStrength_raw = TotalStrength;
    
end
