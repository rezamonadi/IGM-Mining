function W50 = estimate_rew50_injections(injectionRoot, snrCut, pCut)
%ESTIMATE_REW50_INJECTIONS Interpolated 50% global recovery REW threshold.
% Matches the marginal curve in plot_civ_injection_completeness.py:
% unweighted recovery fractions, 0.15-A bins, and the strict S/N cut.

binWidth=0.15; minCount=5;
files=dir(fullfile(injectionRoot,'batch*','recovery_per_injection.csv'));
assert(~isempty(files),'No recovery CSV files found under %s.',injectionRoot);
recName=['recovered_p' sprintf('%02d',round(100*pCut))];
rewAll=[]; recoveredAll=[];
for k=1:numel(files)
    T=readtable(fullfile(files(k).folder,files(k).name));
    need={'rew1548_A','snr',recName};
    assert(all(ismember(need,T.Properties.VariableNames)), ...
        'Required REW50 fields missing from %s.',files(k).name);
    recovered=T.(recName);
    keep=isfinite(T.rew1548_A)&T.rew1548_A>=0&isfinite(T.snr)& ...
        T.snr>snrCut&isfinite(recovered)&(recovered==0|recovered==1);
    rewAll=[rewAll;T.rew1548_A(keep)]; %#ok<AGROW>
    recoveredAll=[recoveredAll;recovered(keep)]; %#ok<AGROW>
end
assert(~isempty(rewAll),'No valid injections pass S/N > %.2f.',snrCut);
edges=0:binWidth:(ceil(max(rewAll)/binWidth)+1)*binWidth;
bin=discretize(rewAll,edges);
valid=isfinite(bin);
n=accumarray(bin(valid),1,[numel(edges)-1 1],@sum,0);
nRecovered=accumarray(bin(valid),recoveredAll(valid), ...
    [numel(edges)-1 1],@sum,0);
completeness=nRecovered./max(n,1);
centers=0.5*(edges(1:end-1)+edges(2:end));
supported=n>=minCount;
cross=find(supported(1:end-1)&supported(2:end)& ...
    completeness(1:end-1)<0.5&completeness(2:end)>=0.5,1,'first');
assert(~isempty(cross),'The recovery curve does not cross 50%% in supported REW bins.');
c1=completeness(cross); c2=completeness(cross+1);
W50=centers(cross)+(0.5-c1)*(centers(cross+1)-centers(cross))/(c2-c1);
end
