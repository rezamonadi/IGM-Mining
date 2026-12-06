function [zCenters, gZ, meta] = build_search_geometry(processedDir, injectionRoot, zEdges, snrCut)
%BUILD_SEARCH_GEOMETRY Estimate the searched path from processed chunks.
% Processed min/max redshift windows supply the geometry. The broad injection
% rows provide the design-weighted S/N>cut sightline sample (inverse spectrum
% selection probability). Targeted runs are excluded to avoid duplicate
% parent sightlines. Geometry is estimated only through the broad-run QSO
% frame; its endpoint is returned in meta.covered_qso_end.

files=dir(fullfile(processedDir,'processed_qsos_tst_REW_fine_doublet_only_S_*_E_*.mat'));
assert(~isempty(files),'No processed QSO chunks found in %s.',processedDir);
ranges=zeros(numel(files),2);
for k=1:numel(files)
    tok=regexp(files(k).name,'_S_(\d+)_E_(\d+)\.mat$','tokens','once');
    assert(~isempty(tok),'Cannot parse processed chunk range: %s',files(k).name);
    ranges(k,:)=[str2double(tok{1}),str2double(tok{2})];
end
[ranges,order]=sortrows(ranges,1); files=files(order);
assert(ranges(1,1)==1&&all(ranges(2:end,1)==ranges(1:end-1,2)+1), ...
    'Processed chunk ranges must cover one continuous sample from index 1.');

csvFiles=dir(fullfile(injectionRoot,'batch*','recovery_per_injection.csv'));
assert(~isempty(csvFiles),'No completed injection recovery CSVs found.');
Rall=table(); broadRanges=zeros(0,2); broadFiles=strings(0,1);
for k=1:numel(csvFiles)
    path=fullfile(csvFiles(k).folder,csvFiles(k).name);
    % Use broad injections only; targeted batches have a finite REW or z
    % lower bound encoded in their folder name.
    if ~contains(path,'zabs_gt_-Inf_rew_gt_-Inf_'), continue; end
    tok=regexp(csvFiles(k).folder,'batch_.*_S_(\d+)_E_(\d+)_seed_','tokens','once');
    assert(~isempty(tok),'Cannot parse injection frame: %s',path);
    frame=[str2double(tok{1}),str2double(tok{2})];
    R=readtable(path,'TextType','string');
    need=["test_index","snr","search_z_min","search_z_max", ...
        "spectrum_selection_probability"];
    assert(all(ismember(need,string(R.Properties.VariableNames))), ...
        'Missing sample-design columns in %s.',path);
    R=R(isfinite(R.test_index)&R.snr>snrCut& ...
        isfinite(R.spectrum_selection_probability)&R.spectrum_selection_probability>0,:);
    R.source_file=repmat(string(path),height(R),1);
    Rall=[Rall;R]; %#ok<AGROW>
    broadRanges(end+1,:)=frame; broadFiles(end+1,1)=string(path); %#ok<AGROW>
end
assert(~isempty(Rall),'No broad injection sightlines pass S/N>%.2f.',snrCut);
assert(numel(unique(Rall.test_index))==height(Rall), ...
    'Broad recovery files repeat test_index; resolve overlap before analysis.');
assert(all(Rall.test_index>=ranges(1,1)&Rall.test_index<=ranges(end,2)), ...
    'An injection test_index lies outside the processed chunks.');

% Require the broad batch frames to tile the analyzed processed range. This
% makes unsupported tail chunks visible and prevents pretending they add path.
[broadRanges,ord]=sortrows(broadRanges,1); broadFiles=broadFiles(ord);
assert(broadRanges(1,1)==ranges(1,1),'Broad injection frames do not start at QSO index 1.');
coveredQsoEnd=broadRanges(1,2);
for k=2:size(broadRanges,1)
    assert(broadRanges(k,1)<=coveredQsoEnd+1, ...
        'Gap in broad injection frames before QSO index %d.',broadRanges(k,1));
    coveredQsoEnd=max(coveredQsoEnd,broadRanges(k,2));
end

zCenters=0.5*(zEdges(1:end-1)+zEdges(2:end)); gZ=zeros(size(zCenters));
matchedCount=0; maxWindowDifference=0;
for k=1:numel(files)
    C=load(fullfile(files(k).folder,files(k).name),'min_z_c4s','max_z_c4s');
    n=ranges(k,2)-ranges(k,1)+1;
    assert(numel(C.min_z_c4s)==n&&numel(C.max_z_c4s)==n, ...
        'Processed search-window dimensions disagree with %s.',files(k).name);
    in=Rall.test_index>=ranges(k,1)&Rall.test_index<=ranges(k,2);
    if ~any(in), continue; end
    row=find(in); local=Rall.test_index(in)-ranges(k,1)+1;
    minZ=C.min_z_c4s(local); minZ=minZ(:);
    maxZ=C.max_z_c4s(local); maxZ=maxZ(:);
    % Confirm recovery metadata points to the same processed sightline.
    dmin=abs(minZ-Rall.search_z_min(in)); dmax=abs(maxZ-Rall.search_z_max(in));
    assert(all(dmin<1e-6&dmax<1e-6), ...
        'Injection/processed search windows disagree in QSO range %d-%d.',ranges(k,1),ranges(k,2));
    weights=1./Rall.spectrum_selection_probability(in);
    matchedCount=matchedCount+numel(row);
    for iz=1:numel(zCenters)
        covers=minZ<=zCenters(iz)&maxZ>=zCenters(iz);
        gZ(iz)=gZ(iz)+sum(weights(covers));
    end
end
assert(matchedCount==height(Rall),'Some sampled injection sightlines were not matched to processed chunks.');
assert(any(gZ>0),'No weighted searched path covers the redshift bins.');
meta=struct('processed_files',{ {files.name} },'processed_ranges',ranges, ...
    'broad_files',broadFiles,'broad_frame_ranges',broadRanges, ...
    'n_broad_injection_sightlines',height(Rall),'n_snr_selected',height(Rall), ...
    'n_processed_sightlines_in_geometry',coveredQsoEnd, ...
    'covered_qso_end',coveredQsoEnd,'uncovered_processed_qso_count', ...
    max(0,ranges(end,2)-coveredQsoEnd),'max_search_window_difference',maxWindowDifference, ...
    'snr_cut_strict',snrCut,'weighting','inverse spectrum_selection_probability', ...
    'z_edges',zEdges,'sightline_index',Rall.test_index, ...
    'sightline_min_z',Rall.search_z_min,'sightline_max_z',Rall.search_z_max, ...
    'sightline_weight',1./Rall.spectrum_selection_probability);
end
