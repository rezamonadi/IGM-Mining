%% Run the injection-calibrated analysis at all requested p_CIV thresholds.
% Each run writes to its own output_snr3_pXX folder.
for pCut = [0.85 0.90 0.95]
    setenv('REW_P_THRESHOLD',sprintf('%.2f',pCut));
    fprintf('\n=== Running S/N > 3, p_CIV > %.2f ===\n',pCut);
    run('run_rew_injection_analysis.m');
end
setenv('REW_P_THRESHOLD','');
