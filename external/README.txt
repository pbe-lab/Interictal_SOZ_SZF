# External code readme

Third-party code included for convenience. Each file keeps its original license and is not covered by this repository's MIT license.

| File | Description | Source | License |
| pdc.m | Partial directed coherence | Khalilian-Gourtani et al. 2024 [4] | MIT
| Af.m | Frequency-domain transfer matrix of an MVAR model, A(f) = I + Σ A_k e^(-2πi·k·f·dt). Used by pdc.m | | Khalilian-Gourtani et al. 2024 [4] | MIT
| delong.m | DeLong's test for comparing AUCs | Rock C. (2026), MATLAB File Exchange [5] | BSD 

[4] Khalilian-Gourtani A, Wang R, Chen X, Yu L, Dugan P, Friedman D, Doyle W, Devinsky O, Wang Y, Flinker A. A corollary discharge circuit in human speech. Proc Natl Acad Sci U S A. 2024 Dec 10; 121(50):e2404121121. doi: 10.1073/pnas.2404121121. Epub 2024 Dec 3. PMID: 39625978; PMCID: PMC11648673.
[5] Rock Christian (2026). DeLong's test for AUC (https://www.mathworks.com/matlabcentral/fileexchange/172309-delong-s-test-for-auc), MATLAB Central File Exchange. Retrieved December 22, 2026.