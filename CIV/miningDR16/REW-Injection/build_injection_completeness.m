function [T, meta, Cdraws] = build_injection_completeness(injectionRoot, snrCut, pCut, nBootstrap)
%BUILD_INJECTION_COMPLETENESS Build weighted empirical REW/redshift recovery.
% Completed recovery CSVs only. Targeted QSO-index frames replace broad-run
% rows within the targeted frame, preventing repeated survey sightlines from
% being counted as additional parent QSOs.

injectionRoot=char(string(injectionRoot));
if nargin<4||isempty(nBootstrap), nBootstrap=1000; end
assert(isscalar(snrCut)&&isfinite(snrCut)&&snrCut>=0,'Invalid S/N cut.');
assert(isscalar(pCut)&&isfinite(pCut)&&pCut>=0&&pCut<1,'Invalid p_CIV cut.');
assert(isscalar(nBootstrap)&&isfinite(nBootstrap)&&nBootstrap>=2&& ...
    nBootstrap==round(nBootstrap),'nBootstrap must be an integer >= 2.');

files = dir(fullfile(injectionRoot,"batch*","recovery_per_injection.csv"));
assert(~isempty(files), 'No completed recovery tables found under %s.', injectionRoot);
allRows = table(); sources = strings(0,1); ranges = zeros(0,2); targeted = false(0,1);
for k = 1:numel(files)
    f = fullfile(files(k).folder,files(k).name);
    R = readtable(f,'TextType','string');
    required = ["test_index","snr","z_abs","rew1548_A", ...
        "search_z_min","search_z_max","allowed_z_length", ...
        "spectrum_selection_probability","z_stratum","snr_stratum"];
    assert(all(ismember(required,string(R.Properties.VariableNames))), ...
        'Missing fields in %s.', f);
recName = ['recovered_p' sprintf('%02d',round(pCut*100))];
    assert(ismember(string(recName),string(R.Properties.VariableNames)), ...
        'Recovery flag %s missing in %s.',recName,f);
    tok = regexp(files(k).folder,'batch_.*_S_(\d+)_E_(\d+)_seed_','tokens','once');
    assert(~isempty(tok),'Cannot parse QSO-index frame from %s.',files(k).folder);
    frame = [str2double(tok{1}),str2double(tok{2})];
    % Broad batches have both injection bounds set to -Inf. Targeted batches
    % set at least one finite REW or redshift lower bound.
    isTarget = ~contains(string(files(k).folder),'zabs_gt_-Inf_rew_gt_-Inf_');
    keep = isfinite(R.snr) & R.snr>snrCut & isfinite(R.z_abs) & ...
        isfinite(R.rew1548_A) & isfinite(R.search_z_min) & ...
        isfinite(R.search_z_max) & R.search_z_max>R.search_z_min & ...
        isfinite(R.allowed_z_length) & ...
        R.allowed_z_length>0 & isfinite(R.spectrum_selection_probability) & ...
        R.spectrum_selection_probability>0;
    R = R(keep,:);
    R.recovered = logical(R.(recName));
    % Each trial's redshift is sampled uniformly over its allowed interval.
    % allowed_z_length/p corrects both that within-sightline sampling and
    % the stratified spectrum selection. Do not divide by the full search
    % interval here: targeted campaigns intentionally truncate their allowed
    % range (for example z_abs>2.5), which is not a detection failure.
    R.weight = R.allowed_z_length ./ R.spectrum_selection_probability;
    R.source_frame_start = repmat(frame(1),height(R),1);
    R.source_frame_end = repmat(frame(2),height(R),1);
    R.is_targeted = repmat(isTarget,height(R),1);
    R.source_file = repmat(string(f),height(R),1);
    allRows = [allRows; R]; %#ok<AGROW>
    sources(end+1,1)=string(f); ranges(end+1,:)=frame; targeted(end+1,1)=isTarget; %#ok<AGROW>
end

% In each test-index frame, retain targeted rows if available; otherwise
% retain broad rows. Test indices outside targeted frames remain broad.
keep = true(height(allRows),1);
targetFrames = ranges(targeted,:);
for k=1:size(targetFrames,1)
    inFrame = allRows.test_index>=targetFrames(k,1) & allRows.test_index<=targetFrames(k,2);
    % This campaign targeted z_abs>2.5 and REW>0.7 A. Preserve broad
    % injections outside those dimensions even in the overlapping QSO frame.
    targetedSupport = inFrame & allRows.is_targeted & ...
        allRows.z_abs>=2.5 & allRows.rew1548_A>=0.7;
    if any(targetedSupport)
        keep(inFrame & ~allRows.is_targeted & ...
            allRows.z_abs>=2.5 & allRows.rew1548_A>=0.7)=false;
    end
end
R = allRows(keep,:);

% Fixed calibrated bins follow the recovery report's REW and z binning.
zEdges = [0 1.4 1.8 2.2 2.5 2.6 3 3.5 4 4.5 5 Inf];
wEdges = [0 .1 .2 .3 .4 .6 .7 .9 1.2 1.5 2 3 5 Inf];
iz = discretize(R.z_abs,zEdges); iw = discretize(R.rew1548_A,wEdges);
assert(all(isfinite(iz)&isfinite(iw)),'Injection values fall outside calibration bins.');
cellId = sub2ind([numel(wEdges)-1,numel(zEdges)-1],iw,iz);
nCell=(numel(wEdges)-1)*(numel(zEdges)-1);
N=accumarray(cellId,1,[nCell 1],@sum,0);
sumW=accumarray(cellId,R.weight,[nCell 1],@sum,0);
sumW2=accumarray(cellId,R.weight.^2,[nCell 1],@sum,0);
sumRecW=accumarray(cellId,R.weight.*double(R.recovered),[nCell 1],@sum,0);
C=nan(nCell,1); has=N>0; C(has)=sumRecW(has)./sumW(has);
nEff=nan(nCell,1); nEff(has)=sumW(has).^2./sumW2(has);
[iwGrid,izGrid]=ndgrid(1:numel(wEdges)-1,1:numel(zEdges)-1);
completenessName=['completeness_p' sprintf('%02d',round(pCut*100))];
T=table(iwGrid(:),izGrid(:),reshape(wEdges(iwGrid(:)),[],1), ...
    reshape(wEdges(iwGrid(:)+1),[],1),reshape(zEdges(izGrid(:)),[],1), ...
    reshape(zEdges(izGrid(:)+1),[],1),N,sumW,sumW2,sumRecW,C,nEff, ...
    'VariableNames',{'W_bin','z_bin','W_min_A','W_max_A','z_min','z_max', ...
    'n_injections','sum_weight','sum_weight_sq','sum_recovered_weight', ...
    completenessName,'n_eff'});
T.supported = T.n_eff>=5;
T.(completenessName)(~T.supported)=NaN;
% Stratified Bayesian cluster bootstrap of the weighted recovery ratio.
% Resample each QSO/test_index group as a unit and preserve design-stratum
% sizes. Jeffreys pseudo-counts prevent degenerate zero/one-only draws.
rngState=rng; rng(271828,'twister'); rngCleanup=onCleanup(@()rng(rngState)); %#ok<NASGU>
[~,~,clusterId]=unique(R.test_index);
nClusters=max(clusterId);
stratumKey=string(R.z_stratum)+"_"+string(R.snr_stratum);
[~,~,rowStratum]=unique(stratumKey);
clusterStratumMin=accumarray(clusterId,rowStratum,[nClusters 1],@min);
clusterStratumMax=accumarray(clusterId,rowStratum,[nClusters 1],@max);
assert(all(clusterStratumMin==clusterStratumMax), ...
    'A test_index appears in more than one injection-design stratum.');
clusterStratum=clusterStratumMin;
nStrata=max(clusterStratum);
avgWeight=nan(nCell,1); avgWeight(has)=sumW(has)./nEff(has);
Cdraws=nan(nCell,nBootstrap);
for b=1:nBootstrap
    clusterMultiplier=zeros(nClusters,1);
    for g=1:nStrata
        ids=find(clusterStratum==g);
        multiplier=-log(max(rand(numel(ids),1),realmin));
        clusterMultiplier(ids)=multiplier.*(numel(ids)/sum(multiplier));
    end
    rowWeight=R.weight.*clusterMultiplier(clusterId);
    bootWeight=accumarray(cellId,rowWeight,[nCell 1],@sum,0);
    bootRecovered=accumarray(cellId,rowWeight.*double(R.recovered),[nCell 1],@sum,0);
    Cdraws(:,b)=(bootRecovered+0.5*avgWeight)./(bootWeight+avgWeight);
end
Cdraws(~T.supported,:)=NaN;
completenessSigma=nan(nCell,1); completeness16=nan(nCell,1);
completeness50=nan(nCell,1); completeness84=nan(nCell,1);
for r=find(T.supported).'
    completenessSigma(r)=std(Cdraws(r,:),0,2);
    q=prctile(Cdraws(r,:),[16 50 84]);
    completeness16(r)=q(1); completeness50(r)=q(2); completeness84(r)=q(3);
end
T.completeness_sigma=completenessSigma;
T.completeness_p16=completeness16;
T.completeness_p50=completeness50;
T.completeness_p84=completeness84;
meta=struct('injection_files',sources,'source_frames',ranges, ...
    'targeted_files',sources(targeted),'snr_cut_strict',snrCut, ...
    'p_civ_cut_strict',pCut,'z_edges',zEdges,'W_edges',wEdges, ...
    'rows_after_snr_and_validity',height(allRows),'rows_used_after_overlap',height(R), ...
    'n_targeted_rows_used',nnz(R.is_targeted),'n_broad_rows_used',nnz(~R.is_targeted), ...
    'n_bootstrap',nBootstrap,'bootstrap_seed',271828, ...
    'bootstrap_method','stratified Bayesian cluster bootstrap by test_index');
end
