%% Injection-calibrated CIV REW distribution and incidence
% Uses existing 256-draw absorber chunks; source workflow is untouched.
close all; clc;

% Edit these paths if the data have moved.
catalogDir = fullfile(fileparts(mfilename('fullpath')),'current_draw_catalog');
injectionRoot = '/home/reza/gpCIVIC/injection_recovery';
processedDir = '/home/reza/gpCIVIC/data/dr16/processed';
anandFile = '/home/reza/civic/Anand2025_Fig9_cumulative_dNdX.csv';
requestedP=str2double(getenv('REW_P_THRESHOLD'));
if ~isfinite(requestedP), requestedP=0.85; end
assert(any(abs(requestedP-[0.85 0.90 0.95])<1e-8), ...
    'REW_P_THRESHOLD must be 0.85, 0.90, or 0.95.');
outputDir = fullfile(pwd,sprintf('output_snr3_p%02d_five_models',round(100*requestedP)));

SNR_threshold=3; p_threshold=requestedP; W_science_min=0.05;
W_plot_max=3.5;
completenessName=['completeness_p' sprintf('%02d',round(100*p_threshold))];
W_thresholds=[0.4 0.6 0.9 1.2]; BW=16;
zEdges=[1.4 1.8 2.2 2.5 2.6 3 3.5 4 4.5 5];
minPanelCount=6400; minPanelWidth=0.1;
zPanelRanges=[]; zPanelEdges=[]; panelN=[]; panelIndex=[];
assert(isfolder(catalogDir)&&isfolder(injectionRoot)&&isfolder(processedDir));
if ~isfolder(outputDir), mkdir(outputDir); end

% Threshold-specific weighted empirical recovery and its bootstrap uncertainty.
[Ctab,Cmeta,CtabDraws]=build_injection_completeness( ...
    injectionRoot,SNR_threshold,p_threshold,1000);
W50=estimate_rew50_injections(injectionRoot,SNR_threshold,p_threshold);
fprintf('Global W_50 for S/N > %.1f and p_CIV > %.2f: %.3f A\n', ...
    SNR_threshold,p_threshold,W50);
writetable(Ctab,fullfile(outputDir,'injection_completeness_support.csv'));
save(fullfile(outputDir,'injection_completeness.mat'),'Ctab','Cmeta','CtabDraws','-v7.3');
[zGeom,gZ,Gmeta]=build_search_geometry(processedDir,injectionRoot,zEdges,SNR_threshold);
Om=0.3; Ol=0.7; dXdz=@(z)(1+z).^2./sqrt(Om*(1+z).^3+Ol);
zEdges=zEdges(:).'; zCenters=0.5*(zEdges(1:end-1)+zEdges(2:end)); nZ=numel(zCenters);
DXz=zeros(1,nZ);
for iz=1:nZ
    zz=linspace(zEdges(iz),zEdges(iz+1),51);
    g=interp1(zGeom,gZ,zz,'nearest','extrap');
    DXz(iz)=trapz(zz,g.*dXdz(zz));
end
DXtotal=sum(DXz);

% Load joint posterior REW and redshift samples.
files=dir(fullfile(catalogDir,'drawedAbsorbers-Smp*-S_*-E_*.mat'));
assert(~isempty(files),'No draw catalog chunks found.');
ranges=zeros(numel(files),2); nSamp=zeros(numel(files),1);
for k=1:numel(files)
    tok=regexp(files(k).name,'^drawedAbsorbers-Smp(\d+)-S_(\d+)-E_(\d+)\.mat$','tokens','once');
    assert(~isempty(tok),'Invalid chunk name %s.',files(k).name);
    nSamp(k)=str2double(tok{1}); ranges(k,:)=[str2double(tok{2}) str2double(tok{3})];
end
[ranges,ord]=sortrows(ranges,1); files=files(ord); nSamp=nSamp(ord);
assert(all(nSamp==nSamp(1)),'Posterior draw counts differ among chunks.');
assert(isequal(ranges,Gmeta.processed_ranges), ...
    'Draw catalog ranges do not match the requested processed chunks.');
analysisQsoMax=Gmeta.covered_qso_end;
Wp=cell(numel(files),1); Zp=cell(numel(files),1); Qp=cell(numel(files),1);
for k=1:numel(files)
    D=load(fullfile(files(k).folder,files(k).name),'drawedAbsorbers'); a=D.drawedAbsorbers;
    need={'qso_idx','SNR','p_c4','W_r_1548_draws','z_abs_draws'};
    assert(all(isfield(a,need)),'Required fields missing from %s.',files(k).name);
    assert(all([a.qso_idx]>=ranges(k,1)&[a.qso_idx]<=ranges(k,2)), ...
        'Chunk index mismatch in %s.',files(k).name);
    a=a([a.SNR]>SNR_threshold&[a.p_c4]>p_threshold&[a.qso_idx]<=analysisQsoMax);
    if isempty(a), continue; end
    nw=numel(a); Wc=cell(nw,1); Zc=cell(nw,1);
    for j=1:nw
        Wc{j}=reshape(a(j).W_r_1548_draws,1,[]);
        Zc{j}=reshape(a(j).z_abs_draws,1,[]);
        assert(numel(Wc{j})==nSamp(k)&&numel(Zc{j})==nSamp(k), ...
            'Invalid posterior draws in %s.',files(k).name);
    end
    Wp{k}=vertcat(Wc{:}); Zp{k}=vertcat(Zc{:});
    Qp{k}=reshape([a.qso_idx],[],1);
    fprintf('%s: %d candidates pass cuts.\n',files(k).name,nw);
end
W=vertcat(Wp{:}); Z=vertcat(Zp{:}); qsoIndex=vertcat(Qp{:}); clear D a Wp Zp Qp
assert(~isempty(W),'No candidates pass S/N>3 and p_CIV>%.2f.',p_threshold);
valid=isfinite(W)&W>=W_science_min&isfinite(Z); nDraw=size(W,2);
fprintf('Using %d candidates with %d paired draws each.\n',size(W,1),nDraw);
fprintf('Analysis includes QSO indices 1-%d; processed rows beyond the completed broad-injection frame are excluded.\n',analysisQsoMax);

% Equal-population REW bins below 1.2 A and fixed bins in the strong tail.
Wref=median(W,2,'omitnan'); Wcore=Wref(Wref>=W_science_min&Wref<1.2);
nTail=4; nCore=BW-nTail;
assert(numel(Wcore)>=nCore,'Too few weak REW candidates for %d bins.',nCore);
eCore=quantile(Wcore,linspace(0,1,nCore+1));
Wedges=unique([eCore(1:end-1),1.2,1.5,2,2.5,3.5],'stable');
nW=numel(Wedges)-1; dW=diff(Wedges); Wctr=0.5*(Wedges(1:end-1)+Wedges(2:end));
W_fit_max=Wedges(end); % Fit the full measured REW range.
assert(W_fit_max>W50,'The fit range does not extend above W50.');

% Pair absorber posterior draws with stratified-bootstrap completeness draws.
assert(size(CtabDraws,2)>=nDraw, ...
    'Fewer completeness bootstrap draws (%d) than absorber posterior draws (%d).', ...
    size(CtabDraws,2),nDraw);
Cdraw=nan(size(W));
calibrationWedges=unique([Ctab.W_min_A;Ctab.W_max_A]);
calibrationZedges=unique([Ctab.z_min;Ctab.z_max]);
calibrationWbin=discretize(W,calibrationWedges);
calibrationZbin=discretize(Z,calibrationZedges);
calibrationCell=nan(size(W));
insideCalibration=isfinite(calibrationWbin)&isfinite(calibrationZbin);
calibrationCell(insideCalibration)=sub2ind( ...
    [numel(calibrationWedges)-1,numel(calibrationZedges)-1], ...
    calibrationWbin(insideCalibration),calibrationZbin(insideCalibration));
for s=1:nDraw
    rows=find(valid(:,s)&isfinite(calibrationCell(:,s)));
    supportedRows=Ctab.supported(calibrationCell(rows,s));
    rows=rows(supportedRows);
    cellRows=calibrationCell(rows,s);
    Cdraw(rows,s)=CtabDraws(cellRows,s);
end

% Form redshift bins with minimum width and minimum median-based absorber count.
WrefPanel=median(W,2,'omitnan'); ZrefPanel=median(Z,2,'omitnan');
hasCompleteness=any(isfinite(Cdraw)&Cdraw>0,2);
panelSample=isfinite(WrefPanel)&WrefPanel>=W50&WrefPanel<W_plot_max& ...
    isfinite(ZrefPanel)&ZrefPanel>=1.4&ZrefPanel<5&hasCompleteness;
zSorted=sort(ZrefPanel(panelSample)); nPanelSample=numel(zSorted);
assert(nPanelSample>=minPanelCount,'Fewer than %d selected absorbers.',minPanelCount);
zPanelEdges=1.4; first=1;
while first+minPanelCount-1<=nPanelSample
    last=first+minPanelCount-1;
    edge=max(zPanelEdges(end)+minPanelWidth,zSorted(last));
    last=find(zSorted<=edge,1,'last');
    if last>=nPanelSample||nPanelSample-last<minPanelCount||5-edge<minPanelWidth
        break;
    end
    edge=max(edge,0.5*(zSorted(last)+zSorted(last+1)));
    if 5-edge<minPanelWidth, break; end
    zPanelEdges(end+1,1)=edge; %#ok<SAGROW>
    first=last+1;
end
zPanelEdges(end+1,1)=5;
nPanels=numel(zPanelEdges)-1; nFitPanels=nPanels;
zPanelRanges=[zPanelEdges(1:end-1),zPanelEdges(2:end)];
panelIndex=discretize(ZrefPanel,zPanelEdges);
panelIndex(~panelSample)=NaN;
panelN=accumarray(panelIndex(panelSample),1,[nPanels 1]);
assert(all(panelN>=minPanelCount)&&all(diff(zPanelEdges)>=minPanelWidth-1e-10), ...
    'Redshift bins do not meet the minimum count and width.');
fprintf('%d f(W_r) panels; %d-%d absorbers per panel above W50.\n', ...
    nPanels,min(panelN),max(panelN));

% Twenty contiguous RA stripes with approximately equal numbers of sampled
% search sightlines. The jackknife uses the same QSO-to-region mapping for
% detected absorbers and for every searched sightline, including nondetections.
nJackRegions=30;
firstChunk=fullfile(processedDir,Gmeta.processed_files{1});
qsoMask=load(firstChunk,'test_ind'); parentRows=find(qsoMask.test_ind(:));
sky=load(fullfile(processedDir,'catalogDR16.mat'),'all_RA_dr16','all_DEC_dr16');
assert(numel(parentRows)>=analysisQsoMax,'test_ind does not cover the analyzed QSO frame.');
qsoRA=double(sky.all_RA_dr16(parentRows)); qsoDec=double(sky.all_DEC_dr16(parentRows));
assert(all(isfinite(qsoRA(1:analysisQsoMax)))&&all(isfinite(qsoDec(1:analysisQsoMax))), ...
    'Missing sky position in the analyzed QSO frame.');
qsoRA=mod(qsoRA(:),360); geomQso=Gmeta.sightline_index(:);
raEdges=quantile(qsoRA(geomQso),linspace(0,1,nJackRegions+1));
raEdges(1)=0; raEdges(end)=360;
assert(all(diff(raEdges)>0),'RA stripes have duplicate boundaries.');
qsoRegion=discretize(qsoRA,raEdges); absorberRegion=qsoRegion(qsoIndex);
geomRegion=qsoRegion(geomQso);
assert(all(isfinite(absorberRegion))&&all(isfinite(geomRegion)),'Sky-region assignment failed.');
gZregion=zeros(nJackRegions,nZ);
for iz=1:nZ
    covers=Gmeta.sightline_min_z(:)<=zGeom(iz)&Gmeta.sightline_max_z(:)>=zGeom(iz);
    gZregion(:,iz)=accumarray(geomRegion(covers),Gmeta.sightline_weight(covers),[nJackRegions 1]);
end
assert(max(abs(sum(gZregion,1)-gZ))<1e-8*max(1,max(gZ)), ...
    'Jackknife regional search paths do not sum to the full search path.');
fprintf('Spatial jackknife: %d RA stripes; region sizes %d-%d sampled sightlines.\n', ...
    nJackRegions,min(accumarray(geomRegion,1)),max(accumarray(geomRegion,1)));

% dN/dX: posterior draws plus Poisson variance for raw and inverse-C weights.
nT=numel(W_thresholds); dU=zeros(nDraw,nZ,nT); dC=nan(nDraw,nZ,nT);
varU=zeros(nDraw,nZ,nT); varC=nan(nDraw,nZ,nT);
for s=1:nDraw
    for iz=1:nZ
        inZ=valid(:,s)&Z(:,s)>=zEdges(iz)&Z(:,s)<zEdges(iz+1);
        for t=1:nT
            use=inZ&W(:,s)>=W_thresholds(t);
            nRaw=nnz(use);
            dU(s,iz,t)=nRaw/DXz(iz);
            varU(s,iz,t)=nRaw/DXz(iz)^2;
            supported=use&isfinite(Cdraw(:,s))&Cdraw(:,s)>0;
            if any(use)&&all(supported(use))
                weights=1./Cdraw(supported,s);
                dC(s,iz,t)=sum(weights)/DXz(iz);
                varC(s,iz,t)=sum(weights.^2)/DXz(iz)^2;
            elseif ~any(use)
                dC(s,iz,t)=0;
                varC(s,iz,t)=0;
            end
        end
    end
end
uMed=squeeze(median(dU,1,'omitnan')); cMed=squeeze(median(dC,1,'omitnan'));
u16dX=squeeze(prctile(dU,16,1)); u84dX=squeeze(prctile(dU,84,1));
c16dX=squeeze(prctile(dC,16,1)); c84dX=squeeze(prctile(dC,84,1));
uPoisson=squeeze(median(sqrt(varU),1,'omitnan'));
cPoisson=squeeze(median(sqrt(varC),1,'omitnan'));
if nT==1, uMed=uMed(:);cMed=cMed(:);u16dX=u16dX(:);u84dX=u84dX(:);c16dX=c16dX(:);c84dX=c84dX(:);uPoisson=uPoisson(:);cPoisson=cPoisson(:);end
uErrLo=sqrt(max(0,uMed-u16dX).^2+uPoisson.^2);
uErrHi=sqrt(max(0,u84dX-uMed).^2+uPoisson.^2);
cErrLo=sqrt(max(0,cMed-c16dX).^2+cPoisson.^2);
cErrHi=sqrt(max(0,c84dX-cMed).^2+cPoisson.^2);
fig=figure('Color','w'); tiledlayout(2,2,'TileSpacing','compact'); clr=lines(nT);
for t=1:nT
    nexttile; hold on; box on; 
    errorbar(zCenters,uMed(:,t),uErrLo(:,t),uErrHi(:,t), ...
        'o--','Color',clr(t,:),'DisplayName',sprintf('Uncorrected, W_r >= %.1f A',W_thresholds(t)));
    errorbar(zCenters,cMed(:,t),cErrLo(:,t),cErrHi(:,t), ...
        's-','Color',clr(t,:),'LineWidth',1.4,'DisplayName',sprintf('Corrected, W_r >= %.1f A',W_thresholds(t)));
    xlabel('z_{CIV}'); ylabel('dN/dX'); set(gca,'YScale','log'); title(sprintf('W_r >= %.1f A',W_thresholds(t)));
    legend('Location','best');
end
sgtitle(sprintf('S/N > 3, p_{CIV} > %.2f; 1.4 \\leq z_{CIV} < 5',p_threshold));
exportgraphics(fig,fullfile(outputDir,'dNdX_corrected_vs_uncorrected.png'),'Resolution',300);

% f(Wr): add Poisson variance, using sum(weight^2) for inverse-C weights.
eU=zeros(nDraw,nW); eC=nan(nDraw,nW);
varEU=zeros(nDraw,nW); varEC=nan(nDraw,nW);
for s=1:nDraw
    for iw=1:nW
        eCsum=0; eCvar=0; allSupported=true;
        for iz=1:nZ
            in=valid(:,s)&Z(:,s)>=zEdges(iz)&Z(:,s)<zEdges(iz+1)& ...
                W(:,s)>=Wedges(iw)&W(:,s)<Wedges(iw+1);
            eU(s,iw)=eU(s,iw)+nnz(in);
            varEU(s,iw)=varEU(s,iw)+nnz(in);
            good=in&isfinite(Cdraw(:,s))&Cdraw(:,s)>0;
            if any(good)
                weights=1./Cdraw(good,s);
                eCsum=eCsum+sum(weights);
                eCvar=eCvar+sum(weights.^2);
            end
            if any(in)&&~all(good(in)), allSupported=false; end
        end
        if allSupported, eC(s,iw)=eCsum; varEC(s,iw)=eCvar; end
    end
end
normEW=dW*DXtotal;
eU=eU./normEW; eC=eC./normEW;
eUPoisson=median(sqrt(varEU)./normEW,1,'omitnan');
eCPoisson=median(sqrt(varEC)./normEW,1,'omitnan');
u=median(eU,1,'omitnan'); c=median(eC,1,'omitnan');
u16=prctile(eU,16,1);u84=prctile(eU,84,1);c16=prctile(eC,16,1);c84=prctile(eC,84,1);
uErrLo=sqrt(max(0,u-u16).^2+eUPoisson.^2); uErrHi=sqrt(max(0,u84-u).^2+eUPoisson.^2);
cErrLo=sqrt(max(0,c-c16).^2+eCPoisson.^2); cErrHi=sqrt(max(0,c84-c).^2+eCPoisson.^2);
showW=Wedges(1:end-1)>=W50;
showFit=showW & Wedges(2:end)<=W_fit_max;
figure('Color','w'); hold on; box on; 
errorbar(Wctr(showW),u(showW),uErrLo(showW),uErrHi(showW),'o--','DisplayName','Uncorrected');
errorbar(Wctr(showW),c(showW),cErrLo(showW),cErrHi(showW),'s-','LineWidth',1.5,'DisplayName','Injection corrected');
set(gca,'XScale','log','YScale','log'); xlabel('W_{r,1548} [A]'); ylabel('f(W_r) = d^2N/(dW_r dX)');
xlim([W50 Wedges(end)]);
legend('Location','best');
title(sprintf('S/N > 3, p_{CIV} > %.2f; W_r\\geq%.2f A',p_threshold,W50));
exportgraphics(gcf,fullfile(outputDir,'fWr_corrected_vs_uncorrected.png'),'Resolution',300);

% Each redshift panel uses its own searched path.
fU_z=zeros(nDraw,nW,nPanels); fC_z=nan(nDraw,nW,nPanels);
varFU_z=zeros(nDraw,nW,nPanels); varFC_z=nan(nDraw,nW,nPanels);
DXpanel=zeros(1,nPanels);
DXregion=zeros(nJackRegions,nPanels);
fCregion=nan(nDraw,nW,nPanels,nJackRegions);
for p=1:nPanels
    zlo=zPanelRanges(p,1); zhi=zPanelRanges(p,2);
    DXpanel(p)=integrate_search_path(zlo,zhi,zGeom,gZ,dXdz);
    assert(isfinite(DXpanel(p))&&DXpanel(p)>0, ...
        'No positive searched path in z panel %.2f-%.2f.',zlo,zhi);
    for j=1:nJackRegions
        DXregion(j,p)=integrate_search_path(zlo,zhi,zGeom,gZregion(j,:),dXdz);
    end
    for s=1:nDraw
        inZ=valid(:,s)&panelIndex==p;
        for iw=1:nW
            in=inZ&W(:,s)>=Wedges(iw)&W(:,s)<Wedges(iw+1);
            nRaw=nnz(in);
            fU_z(s,iw,p)=nRaw/(dW(iw)*DXpanel(p));
            varFU_z(s,iw,p)=nRaw/(dW(iw)*DXpanel(p))^2;
            good=in&isfinite(Cdraw(:,s))&Cdraw(:,s)>0;
            if ~any(in)
                fC_z(s,iw,p)=0;
                varFC_z(s,iw,p)=0;
            elseif all(good(in))
                weights=1./Cdraw(good,s);
                fC_z(s,iw,p)=sum(weights)/(dW(iw)*DXpanel(p));
                varFC_z(s,iw,p)=sum(weights.^2)/(dW(iw)*DXpanel(p))^2;
                regional=accumarray(absorberRegion(good),weights,[nJackRegions 1]);
                fCregion(s,iw,p,:)=reshape(regional,1,1,1,[]);
            end
            if ~any(in), fCregion(s,iw,p,:)=0; end
        end
    end
end
% Leave each sky region out, using the median across the paired posterior
% and completeness draws. Both numerator and searched path are reduced.
jackknifeValues=nan(nJackRegions,nW,nPanels);
for p=1:nPanels
    for j=1:nJackRegions
        remainingPath=DXpanel(p)-DXregion(j,p);
        assert(remainingPath>0,'A jackknife region removes the full searched path.');
        regionCounts=reshape(fCregion(:,:,p,j),nDraw,nW);
        omitted=(fC_z(:,:,p).*reshape(dW,1,[])*DXpanel(p)-regionCounts) ...
            ./reshape(dW,1,[])/remainingPath;
        jackknifeValues(j,:,p)=median(omitted,1,'omitnan');
    end
end
fUmed=reshape(median(fU_z,1,'omitnan'),nW,nFitPanels);
fCmed=reshape(median(fC_z,1,'omitnan'),nW,nFitPanels);
fU16=reshape(prctile(fU_z,16,1),nW,nFitPanels);
fU84=reshape(prctile(fU_z,84,1),nW,nFitPanels);
fC16=reshape(prctile(fC_z,16,1),nW,nFitPanels);
fC84=reshape(prctile(fC_z,84,1),nW,nFitPanels);
fUPoisson=reshape(median(sqrt(varFU_z),1,'omitnan'),nW,nFitPanels);
fCPoisson=reshape(median(sqrt(varFC_z),1,'omitnan'),nW,nFitPanels);
fUErrLo=sqrt(max(0,fUmed-fU16).^2+fUPoisson.^2);
fUErrHi=sqrt(max(0,fU84-fUmed).^2+fUPoisson.^2);
fCErrLo=sqrt(max(0,fCmed-fC16).^2+fCPoisson.^2);
fCErrHi=sqrt(max(0,fC84-fCmed).^2+fCPoisson.^2);
figZ=figure('Color','w','Position',[80 80 1800 1350]);
panelColumns=ceil(sqrt(nPanels)); panelRows=ceil(nPanels/panelColumns);
layoutZ=tiledlayout(figZ,panelRows,panelColumns,'TileSpacing','compact','Padding','compact');
finiteEdges=[Ctab.W_min_A(:);Ctab.W_max_A(isfinite(Ctab.W_max_A))];
fitWedges=sort(unique([W50;finiteEdges(finiteEdges>W50&finiteEdges<W_fit_max);W_fit_max]));
zFitRanges=zPanelRanges;
nFitPanelAbsorbers=panelN;
fitEdgesByPanel=cell(nFitPanels,1); fitExposureByPanel=cell(nFitPanels,1);
for p=1:nFitPanels
    zlo=zFitRanges(p,1); zhi=zFitRanges(p,2);
    zFitBins=find(zEdges(1:end-1)<zhi&zEdges(2:end)>zlo);
    fitExposure=zeros(numel(fitWedges)-1,nDraw);
    for j=1:size(fitExposure,1)
        wmid=0.5*(fitWedges(j)+fitWedges(j+1));
        for iz=zFitBins
            segLo=max(zlo,zEdges(iz)); segHi=min(zhi,zEdges(iz+1));
            if segHi<=segLo, continue; end
            row=find(Ctab.W_min_A<=wmid&Ctab.W_max_A>wmid& ...
                abs(Ctab.z_min-zEdges(iz))<1e-9&abs(Ctab.z_max-zEdges(iz+1))<1e-9);
            assert(numel(row)==1&&Ctab.supported(row), ...
                'Unsupported completeness cell in fit range W=%.3f-%.3f, z=%.2f-%.2f.', ...
                fitWedges(j),fitWedges(j+1),zEdges(iz),zEdges(iz+1));
            assert(all(isfinite(CtabDraws(row,1:nDraw))), ...
                'Missing completeness bootstrap draw in a fitted cell.');
            segmentPath=integrate_search_path(segLo,segHi,zGeom,gZ,dXdz);
            fitExposure(j,:)=fitExposure(j,:)+ ...
                CtabDraws(row,1:nDraw)*segmentPath;
        end
    end
    assert(all(isfinite(fitExposure(:))&fitExposure(:)>0), ...
        'Nonpositive effective path in redshift panel %.2f-%.2f.',zlo,zhi);
    fitEdgesByPanel{p}=fitWedges;
    fitExposureByPanel{p}=fitExposure;
end
f0Draws=nan(nDraw,nFitPanels); betaLowDraws=nan(nDraw,nFitPanels);
betaHighDraws=nan(nDraw,nFitPanels); WbreakDraws=nan(nDraw,nFitPanels);
bplBoundDraws=false(nDraw,nFitPanels);
schechterDraws=nan(nDraw,nFitPanels,4); doubleExpDraws=nan(nDraw,nFitPanels,4);
schechterBound=false(nDraw,nFitPanels); doubleExpBound=false(nDraw,nFitPanels);
singlePowerDraws=nan(nDraw,nFitPanels,4); singleExpDraws=nan(nDraw,nFitPanels,4);
singlePowerBound=false(nDraw,nFitPanels); singleExpBound=false(nDraw,nFitPanels);
nFitDraws=zeros(nDraw,nFitPanels);
for s=1:nDraw
    for p=1:nFitPanels
        use=valid(:,s)&panelIndex==p;
        use=use& ...
            W(:,s)>=W50&W(:,s)<W_fit_max&isfinite(Cdraw(:,s))&Cdraw(:,s)>0;
        nFitDraws(s,p)=nnz(use);
        [f0Draws(s,p),betaLowDraws(s,p),betaHighDraws(s,p), ...
            WbreakDraws(s,p),bplBoundDraws(s,p)]=fit_broken_powerlaw_mle( ...
            W(use,s),fitEdgesByPanel{p},fitExposureByPanel{p}(:,s));
        [sp,sb]=fit_extra_rew_model(W(use,s),fitEdgesByPanel{p},fitExposureByPanel{p}(:,s),'schechter');
        [dp,db]=fit_extra_rew_model(W(use,s),fitEdgesByPanel{p},fitExposureByPanel{p}(:,s),'double');
        [pp,pb]=fit_extra_rew_model(W(use,s),fitEdgesByPanel{p},fitExposureByPanel{p}(:,s),'power');
        [ep,eb]=fit_extra_rew_model(W(use,s),fitEdgesByPanel{p},fitExposureByPanel{p}(:,s),'exponential');
        schechterDraws(s,p,:)=reshape(sp,1,1,4); doubleExpDraws(s,p,:)=reshape(dp,1,1,4);
        singlePowerDraws(s,p,:)=reshape(pp,1,1,4); singleExpDraws(s,p,:)=reshape(ep,1,1,4);
        schechterBound(s,p)=sb; doubleExpBound(s,p)=db;
        singlePowerBound(s,p)=pb; singleExpBound(s,p)=eb;
    end
    if mod(s,16)==0||s==nDraw, fprintf('Fitted posterior draw %d/%d.\n',s,nDraw); end
end
schechterQ=nan(nFitPanels,4,3); doubleExpQ=nan(nFitPanels,4,3);
singlePowerQ=nan(nFitPanels,4,3); singleExpQ=nan(nFitPanels,4,3);
for p=1:nFitPanels
    for j=1:4
        a=schechterDraws(:,p,j); a=a(isfinite(a));
        if ~isempty(a), schechterQ(p,j,:)=reshape(prctile(a,[16 50 84]),1,1,3); end
        a=doubleExpDraws(:,p,j); a=a(isfinite(a));
        if ~isempty(a), doubleExpQ(p,j,:)=reshape(prctile(a,[16 50 84]),1,1,3); end
        a=singlePowerDraws(:,p,j); a=a(isfinite(a));
        if ~isempty(a), singlePowerQ(p,j,:)=reshape(prctile(a,[16 50 84]),1,1,3); end
        a=singleExpDraws(:,p,j); a=a(isfinite(a));
        if ~isempty(a), singleExpQ(p,j,:)=reshape(prctile(a,[16 50 84]),1,1,3); end
    end
end
f0Q=nan(nFitPanels,3); betaLowQ=nan(nFitPanels,3);
betaHighQ=nan(nFitPanels,3); WbreakQ=nan(nFitPanels,3);
nFits=zeros(nFitPanels,1); nBplBoundDraws=zeros(nFitPanels,1);
for p=1:nFitPanels
    nFits(p)=nnz(isfinite(f0Draws(:,p))&isfinite(betaLowDraws(:,p))& ...
        isfinite(betaHighDraws(:,p))&isfinite(WbreakDraws(:,p)));
    nBplBoundDraws(p)=nnz(bplBoundDraws(:,p));
    if nFits(p)>0
        f0Q(p,:)=prctile(f0Draws(isfinite(f0Draws(:,p)),p),[16 50 84]);
        betaLowQ(p,:)=prctile(betaLowDraws(isfinite(betaLowDraws(:,p)),p),[16 50 84]);
        betaHighQ(p,:)=prctile(betaHighDraws(isfinite(betaHighDraws(:,p)),p),[16 50 84]);
        WbreakQ(p,:)=prctile(WbreakDraws(isfinite(WbreakDraws(:,p)),p),[16 50 84]);
    end
end
assert(all(nFits==nDraw), ...
    'Broken-power-law fits succeeded for only %s of %d draws by panel.', ...
    mat2str(nFits.'),nDraw);
chiSquare=nan(nFitPanels,1); chiSquareDof=zeros(nFitPanels,1);
nGofBins=zeros(nFitPanels,1); reducedChiSquare=nan(nFitPanels,1);
diagonalChiSquare=nan(nFitPanels,1); diagonalReducedChiSquare=nan(nFitPanels,1);
covarianceRank=zeros(nFitPanels,1); covarianceDraws=zeros(nFitPanels,1);
gofCovariance=cell(nFitPanels,1); gofBinCenters=cell(nFitPanels,1);
extraChi=nan(nFitPanels,4); extraReducedChi=nan(nFitPanels,4);
extraDof=zeros(nFitPanels,4);
jackChi=nan(nFitPanels,5); jackReducedChi=nan(nFitPanels,5);
jackDof=zeros(nFitPanels,5); jackRank=zeros(nFitPanels,1);
jackCovariance=cell(nFitPanels,1); jackSamplingCovariance=cell(nFitPanels,1);
combinedChi=nan(nFitPanels,5); combinedReducedChi=nan(nFitPanels,5);
combinedDof=zeros(nFitPanels,5); combinedRank=zeros(nFitPanels,1);
combinedCovariance=cell(nFitPanels,1);
jackErrorComparison=table();
for p=1:nFitPanels
    modelBin=nan(nW,1);
    for iw=find(showFit(:)).'
        a=Wedges(iw); b=min(Wedges(iw+1),W_fit_max); width=b-a;
        if width<=0, continue; end
        modelBin(iw)=broken_powerlaw_bin_average(f0Q(p,2),betaLowQ(p,2), ...
            betaHighQ(p,2),WbreakQ(p,2),a,b);
    end
    observed=fCmed(:,p);
    sigmaLo=fCErrLo(:,p); sigmaHi=fCErrHi(:,p);
    useGof=showFit(:)&isfinite(observed)&observed>0&isfinite(modelBin)& ...
        isfinite(sigmaLo)&isfinite(sigmaHi);
    residual=observed(useGof)-modelBin(useGof);
    sigma=sigmaHi(useGof);
    above=residual>0; sigmaLower=sigmaLo(useGof); sigma(above)=sigmaLower(above);
    if any(sigma<=0|~isfinite(sigma)), continue; end
    nGofBins(p)=numel(residual);
    diagonalDof=nGofBins(p)-4;
    if diagonalDof>0
        diagonalChiSquare(p)=sum((residual./sigma).^2);
        diagonalReducedChiSquare(p)=diagonalChiSquare(p)/diagonalDof;
    end

    % Use covariance from paired absorber/completeness draws, then add
    % independent Poisson counting variances on its diagonal.
    binIds=find(useGof);
    drawValues=reshape(fC_z(:,binIds,p),nDraw,numel(binIds));
    completeDraw=all(isfinite(drawValues),2);
    covarianceDraws(p)=nnz(completeDraw);
    if covarianceDraws(p)<2, continue; end
    posteriorCovariance=cov(drawValues(completeDraw,:),0);
    poissonVariance=median(varFC_z(:,binIds,p),1,'omitnan');
    if any(~isfinite(poissonVariance)|poissonVariance<0), continue; end
    covarianceMatrix=posteriorCovariance+diag(poissonVariance);
    covarianceMatrix=0.5*(covarianceMatrix+covarianceMatrix.');
    [eigenvectors,eigenvalueMatrix]=eig(covarianceMatrix);
    eigenvalues=diag(eigenvalueMatrix);
    eigenTolerance=max(abs(eigenvalues))*1e-10;
    keepEigenvalue=isfinite(eigenvalues)&eigenvalues>eigenTolerance;
    covarianceRank(p)=nnz(keepEigenvalue);
    gofCovariance{p}=covarianceMatrix;
    gofBinCenters{p}=Wctr(binIds);
    jackRows=reshape(jackknifeValues(:,binIds,p),nJackRegions,numel(binIds));
    if all(isfinite(jackRows),'all')
        jackCentered=jackRows-mean(jackRows,1);
        jackSampling=(nJackRegions-1)/nJackRegions*(jackCentered.'*jackCentered);
        jackMatrix=posteriorCovariance+jackSampling;
        jackMatrix=0.5*(jackMatrix+jackMatrix.');
        [jackVectors,jackDiagonal]=eig(jackMatrix);
        jackEigenvalues=diag(jackDiagonal);
        jackKeep=isfinite(jackEigenvalues)&jackEigenvalues>max(abs(jackEigenvalues))*1e-10;
        jackRank(p)=nnz(jackKeep);
        jackCovariance{p}=jackMatrix; jackSamplingCovariance{p}=jackSampling;
        % Sensitivity comparison: the jackknife includes counting noise, so
        % adding Poisson here may count that contribution twice.
        combinedMatrix=jackMatrix+diag(poissonVariance);
        combinedMatrix=0.5*(combinedMatrix+combinedMatrix.');
        [combinedVectors,combinedDiagonal]=eig(combinedMatrix);
        combinedEigenvalues=diag(combinedDiagonal);
        combinedKeep=isfinite(combinedEigenvalues)& ...
            combinedEigenvalues>max(abs(combinedEigenvalues))*1e-10;
        combinedRank(p)=nnz(combinedKeep); combinedCovariance{p}=combinedMatrix;
        combinedDof(p,1)=combinedRank(p)-4;
        if combinedDof(p,1)>0
            cres=combinedVectors(:,combinedKeep)'*residual;
            combinedChi(p,1)=sum(cres.^2./combinedEigenvalues(combinedKeep));
            combinedReducedChi(p,1)=combinedChi(p,1)/combinedDof(p,1);
        end
        comparison=table(repmat(zFitRanges(p,1),numel(binIds),1), ...
            repmat(zFitRanges(p,2),numel(binIds),1),reshape(Wedges(binIds),[],1), ...
            reshape(Wedges(binIds+1),[],1),observed(binIds),sqrt(poissonVariance(:)), ...
            sqrt(max(0,diag(jackSampling))),sqrt(max(0,diag(posteriorCovariance))), ...
            'VariableNames',{'z_min','z_max','W_min_A','W_max_A','fWr', ...
            'poisson_sigma','jackknife_sampling_sigma','posterior_completeness_sigma'});
        jackErrorComparison=[jackErrorComparison;comparison]; %#ok<AGROW>
        jackDof(p,1)=jackRank(p)-4;
        if jackDof(p,1)>0
            jres=jackVectors(:,jackKeep)'*residual;
            jackChi(p,1)=sum(jres.^2./jackEigenvalues(jackKeep));
            jackReducedChi(p,1)=jackChi(p,1)/jackDof(p,1);
        end
    end
    chiSquareDof(p)=covarianceRank(p)-4;
    if chiSquareDof(p)>0
        projectedResidual=eigenvectors(:,keepEigenvalue)'*residual;
        chiSquare(p)=sum(projectedResidual.^2./eigenvalues(keepEigenvalue));
        reducedChiSquare(p)=chiSquare(p)/chiSquareDof(p);
    end
    for m=1:4
        if m==1, params=reshape(schechterQ(p,:,2),1,4); nparam=3; kind='schechter';
        elseif m==2, params=reshape(doubleExpQ(p,:,2),1,4); nparam=4; kind='double';
        elseif m==3, params=reshape(singlePowerQ(p,:,2),1,4); nparam=2; kind='power';
        else, params=reshape(singleExpQ(p,:,2),1,4); nparam=2; kind='exponential'; end
        extraDof(p,m)=covarianceRank(p)-nparam;
        if any(~isfinite(params(1:nparam)))||extraDof(p,m)<=0, continue; end
        mb=nan(numel(binIds),1);
        for j=1:numel(binIds)
            iw=binIds(j); a=Wedges(iw); b=min(Wedges(iw+1),W_fit_max);
            xx=linspace(a,b,101); mb(j)=trapz(xx,extra_rew_eval(params,xx,kind))/(b-a);
        end
        rr=observed(binIds)-mb;
        projected=eigenvectors(:,keepEigenvalue)'*rr;
        extraChi(p,m)=sum(projected.^2./eigenvalues(keepEigenvalue));
        extraReducedChi(p,m)=extraChi(p,m)/extraDof(p,m);
        if jackRank(p)>nparam
            jackDof(p,m+1)=jackRank(p)-nparam;
            jres=jackVectors(:,jackKeep)'*rr;
            jackChi(p,m+1)=sum(jres.^2./jackEigenvalues(jackKeep));
            jackReducedChi(p,m+1)=jackChi(p,m+1)/jackDof(p,m+1);
        end
        if combinedRank(p)>nparam
            combinedDof(p,m+1)=combinedRank(p)-nparam;
            cres=combinedVectors(:,combinedKeep)'*rr;
            combinedChi(p,m+1)=sum(cres.^2./combinedEigenvalues(combinedKeep));
            combinedReducedChi(p,m+1)=combinedChi(p,m+1)/combinedDof(p,m+1);
        end
    end
end
Tfit=table(zFitRanges(:,1),zFitRanges(:,2),repmat(W50,nFitPanels,1), ...
    nFitPanelAbsorbers,repmat(W_fit_max,nFitPanels,1),nFits, ...
    f0Q(:,1),f0Q(:,2),f0Q(:,3),betaLowQ(:,1),betaLowQ(:,2),betaLowQ(:,3), ...
    betaHighQ(:,1),betaHighQ(:,2),betaHighQ(:,3),WbreakQ(:,1),WbreakQ(:,2), ...
    WbreakQ(:,3),nBplBoundDraws,nGofBins,covarianceDraws,covarianceRank, ...
    chiSquareDof,chiSquare,reducedChiSquare,diagonalChiSquare,diagonalReducedChiSquare, ...
    'VariableNames',{'z_min','z_max','W50_A','n_panel_absorbers','W_fit_max_A', ...
    'n_draw_fits','f0_p16','f0_median','f0_p84','beta_low_p16','beta_low_median', ...
    'beta_low_p84','beta_high_p16','beta_high_median','beta_high_p84', ...
    'Wbreak_p16_A','Wbreak_median_A','Wbreak_p84_A','n_boundary_draws', ...
    'n_gof_bins','n_covariance_draws','covariance_rank','chi2_dof', ...
    'chi2_covariance','reduced_chi2_covariance','chi2_diagonal', ...
    'reduced_chi2_diagonal'});
Tfit.jackknife_covariance_rank=jackRank;
Tfit.bpl_jackknife_chi2=jackChi(:,1);
Tfit.bpl_jackknife_dof=jackDof(:,1);
Tfit.bpl_jackknife_reduced_chi2=jackReducedChi(:,1);
Tfit.combined_covariance_rank=combinedRank;
Tfit.bpl_combined_chi2=combinedChi(:,1);
Tfit.bpl_combined_dof=combinedDof(:,1);
Tfit.bpl_combined_reduced_chi2=combinedReducedChi(:,1);
modelNames={'schechter','double_exp','single_power','single_exp'};
parameterNames={{'norm','alpha','wstar'},{'norm','mix','w_short','w_long'}, ...
    {'norm','beta'},{'norm','alpha'}};
for m=1:4
    if m==1, q=schechterQ; draws=schechterDraws; bound=schechterBound;
    elseif m==2, q=doubleExpQ; draws=doubleExpDraws; bound=doubleExpBound;
    elseif m==3, q=singlePowerQ; draws=singlePowerDraws; bound=singlePowerBound;
    else, q=singleExpQ; draws=singleExpDraws; bound=singleExpBound; end
    prefix=modelNames{m}; names=parameterNames{m};
    Tfit.([prefix '_n_fits'])=sum(all(isfinite(draws(:,:,1:numel(names))),3),1).';
    Tfit.([prefix '_n_boundary'])=sum(bound,1).';
    for j=1:numel(names)
        for k=1:3
            suffix={'p16','median','p84'};
            Tfit.([prefix '_' names{j} '_' suffix{k}])=q(:,j,k);
        end
    end
    Tfit.([prefix '_chi2'])=extraChi(:,m);
    Tfit.([prefix '_chi2_dof'])=extraDof(:,m);
    Tfit.([prefix '_reduced_chi2'])=extraReducedChi(:,m);
    Tfit.([prefix '_jackknife_chi2'])=jackChi(:,m+1);
    Tfit.([prefix '_jackknife_dof'])=jackDof(:,m+1);
    Tfit.([prefix '_jackknife_reduced_chi2'])=jackReducedChi(:,m+1);
    Tfit.([prefix '_combined_chi2'])=combinedChi(:,m+1);
    Tfit.([prefix '_combined_dof'])=combinedDof(:,m+1);
    Tfit.([prefix '_combined_reduced_chi2'])=combinedReducedChi(:,m+1);
end
% Display Poisson and jackknife sampling contributions together. The latter
% already contains some counting variation, so this is a sensitivity choice.
jackSigma=nan(nW,nPanels);
for p=1:nPanels
    for iw=1:nW
        v=jackknifeValues(:,iw,p);
        if all(isfinite(v))
            jackSigma(iw,p)=sqrt((nJackRegions-1)/nJackRegions*sum((v-mean(v)).^2));
        end
    end
end
combinedErrLo=sqrt(fCErrLo.^2+jackSigma.^2);
combinedErrHi=sqrt(fCErrHi.^2+jackSigma.^2);
for p=1:nFitPanels
    ax=nexttile(layoutZ); hold(ax,'on'); box(ax,'on');
    xFit=linspace(W50,W_plot_max,200);
    fitted=isfinite(f0Draws(:,p))&isfinite(betaLowDraws(:,p))& ...
        isfinite(betaHighDraws(:,p))&isfinite(WbreakDraws(:,p));
    bplCurves=nan(nnz(fitted),numel(xFit)); drawIds=find(fitted);
    for jj=1:numel(drawIds)
        s=drawIds(jj);
        bplCurves(jj,:)=broken_powerlaw_eval(f0Draws(s,p),betaLowDraws(s,p), ...
            betaHighDraws(s,p),WbreakDraws(s,p),xFit);
    end
    bplLow=prctile(bplCurves,16,1); bplHigh=prctile(bplCurves,84,1);
    bplY=broken_powerlaw_eval(f0Q(p,2),betaLowQ(p,2),betaHighQ(p,2),WbreakQ(p,2),xFit);
    fitColor=[0.05 0.45 0.25]; dataColor=[0.12 0.42 0.78];
    hBpl=plot(ax,xFit,bplY,'-','Color',fitColor,'LineWidth',1.6);
    sp=reshape(schechterQ(p,:,2),1,4); dp=reshape(doubleExpQ(p,:,2),1,4);
    hSch=plot(ax,xFit,extra_rew_eval(sp,xFit,'schechter'),'--','Color',[.75 .15 .12],'LineWidth',1.2);
    hDouble=plot(ax,xFit,extra_rew_eval(dp,xFit,'double'),'-.','Color',[.5 .2 .7],'LineWidth',1.2);
    pp=reshape(singlePowerQ(p,:,2),1,4); ep=reshape(singleExpQ(p,:,2),1,4);
    hPower=plot(ax,xFit,extra_rew_eval(pp,xFit,'power'),'--','Color',[.1 .55 .7],'LineWidth',1.1);
    hExp=plot(ax,xFit,extra_rew_eval(ep,xFit,'exponential'),'--','Color',[.85 .45 0],'LineWidth',1.1);
    plot(ax,xFit,bplLow,':','Color',fitColor,'LineWidth',1.1,'HandleVisibility','off');
    plot(ax,xFit,bplHigh,':','Color',fitColor,'LineWidth',1.1,'HandleVisibility','off');
    errorbar(ax,Wctr(showFit),fCmed(showFit,p),combinedErrLo(showFit,p),combinedErrHi(showFit,p), ...
        'o','Color',dataColor,'MarkerFaceColor',dataColor,'MarkerSize',4, ...
        'LineStyle','none','LineWidth',1.0,'CapSize',4,'HandleVisibility','off');
    excluded=showW&~showFit;
    errorbar(ax,Wctr(excluded),fCmed(excluded,p),combinedErrLo(excluded,p),combinedErrHi(excluded,p), ...
        'o','Color',dataColor,'MarkerFaceColor','none','MarkerSize',4, ...
        'LineStyle','none','LineWidth',1.0,'CapSize',4,'HandleVisibility','off');
    set(ax,'YScale','log');
    xlim(ax,[W50 W_plot_max]);
    panelTitle=sprintf('$%.3f \\leq z_{\\rm CIV} < %.3f$', ...
        zFitRanges(p,1),zFitRanges(p,2));
    title(ax,panelTitle,'Interpreter','latex','FontSize',9);
    if p==1
        legend(ax,[hBpl hSch hDouble hPower hExp],{'Broken power law','Schechter','Double exponential','Power law','Exponential'},'Location','southwest','FontSize',5);
    end
    xlabel(ax,'W_{r,1548} [A]','FontSize',8); ylabel(ax,'f(W_r)','FontSize',8);
    if isfinite(f0Q(p,2))&&isfinite(betaLowQ(p,2))&&isfinite(betaHighQ(p,2))
        fitLabel=sprintf(['$N_{\\rm panel}=%d$\n$\\beta_{low}=%.2f, \\beta_{high}=%.2f$\n' ...
            '$W_{break}=%.2f\\,\\AA$\n' ...
            '$\\chi^2_{\\nu,\\rm comb}$: BPL %.2f, Sch %.2f, 2exp %.2f\n' ...
            'Power %.2f, Exp %.2f'], ...
            nFitPanelAbsorbers(p),betaLowQ(p,2),betaHighQ(p,2),WbreakQ(p,2), ...
            combinedReducedChi(p,1),combinedReducedChi(p,2),combinedReducedChi(p,3), ...
            combinedReducedChi(p,4),combinedReducedChi(p,5));
        text(ax,0.97,0.97,fitLabel,'Units','normalized','HorizontalAlignment','right', ...
            'VerticalAlignment','top','Interpreter','latex','FontSize',6.5, ...
            'BackgroundColor','w','Margin',1);
    end
end
title(layoutZ,sprintf('S/N > 3, p_{CIV} > %.2f; fit %.2f <= W_r < %.2f A; Poisson + jackknife', ...
    p_threshold,W50,W_fit_max));
exportgraphics(figZ,fullfile(outputDir,'fWr_by_redshift_hybrid_bins.png'),'Resolution',300);
exportgraphics(figZ,fullfile(outputDir,'fWr_by_redshift_hybrid_bins.pdf'),'ContentType','vector');
writetable(Tfit,fullfile(outputDir,'fWr_broken_powerlaw_fit_by_redshift.csv'));
writetable(jackErrorComparison,fullfile(outputDir,'fWr_jackknife_error_comparison.csv'));

Tewd=table(reshape(Wedges(1:end-1),[],1),reshape(Wedges(2:end),[],1), ...
    Wctr(:),u(:),u16(:),u84(:),eUPoisson(:), ...
    c(:),c16(:),c84(:),eCPoisson(:), ...
    'VariableNames',{'W_min_A','W_max_A','W_center_A','fWr_uncorrected','uncorrected_p16', ...
    'uncorrected_p84','uncorrected_poisson_sigma','fWr_corrected','corrected_p16','corrected_p84', ...
    'corrected_poisson_sigma'});
Tewd=Tewd(Tewd.W_min_A>=W50,:);
Tdx=table(repmat(zCenters(:),nT,1),repelem(W_thresholds(:),nZ),reshape(uMed,[],1), ...
    reshape(u16dX,[],1),reshape(u84dX,[],1),reshape(uPoisson,[],1),reshape(cMed,[],1), ...
    reshape(c16dX,[],1),reshape(c84dX,[],1),reshape(cPoisson,[],1), ...
    'VariableNames',{'z_center','W_min_A','dNdX_uncorrected','uncorrected_p16','uncorrected_p84', ...
    'uncorrected_poisson_sigma','dNdX_corrected','corrected_p16','corrected_p84','corrected_poisson_sigma'});
writetable(Tewd,fullfile(outputDir,'fWr_corrected_vs_uncorrected.csv'));
writetable(Tdx,fullfile(outputDir,'dNdX_corrected_vs_uncorrected.csv'));
save(fullfile(outputDir,'rew_injection_analysis.mat'),'Tewd','Tdx','Tfit','Ctab','Cmeta', ...
    'CtabDraws','Gmeta','W50','W_fit_max','W_plot_max','f0Draws','betaLowDraws','betaHighDraws', ...
    'WbreakDraws','bplBoundDraws','schechterDraws','doubleExpDraws', ...
    'schechterBound','doubleExpBound','singlePowerDraws','singleExpDraws', ...
    'singlePowerBound','singleExpBound','fitWedges','fitExposureByPanel', ...
    'gofCovariance','gofBinCenters','jackCovariance','jackSamplingCovariance','combinedCovariance', ...
    'jackknifeValues','jackSigma','raEdges','DXregion','nJackRegions', ...
    'Wedges','zEdges','zPanelRanges','zFitRanges','zPanelEdges','panelN', ...
    'nFitPanelAbsorbers','panelIndex','nFitDraws','minPanelCount','minPanelWidth', ...
    'DXpanel','fU_z','fC_z','fUPoisson','fCPoisson', ...
    'W_thresholds','DXz','DXtotal','dU','dC','varU','varC','eU','eC','varEU','varEC', ...
    'SNR_threshold','p_threshold','-v7.3');
plot_fwr_measurements(fullfile(outputDir,'rew_injection_analysis.mat'),outputDir);
plot_dndx_comparison(string(fullfile(outputDir,'dNdX_corrected_vs_uncorrected.csv')), ...
    string(anandFile),string(fullfile(outputDir,'rew_injection_analysis.mat')),string(outputDir));
fprintf('Results written to %s\n',outputDir);

function dx = integrate_search_path(zlo,zhi,zGeom,gZ,dXdz)
% Integrate the searched absorption path over an arbitrary redshift interval.
zz=linspace(zlo,zhi,51);
g=interp1(zGeom,gZ,zz,'nearest','extrap');
dx=trapz(zz,g.*dXdz(zz));
end

function fbar=broken_powerlaw_bin_average(f0,betaLow,betaHigh,Wbreak,a,b)
% Average the continuous broken power law over one plotted REW bin.
if a>=Wbreak
    integral=power_segment_integral(a,b,Wbreak,betaHigh);
elseif b<=Wbreak
    integral=power_segment_integral(a,b,Wbreak,betaLow);
else
    integral=power_segment_integral(a,Wbreak,Wbreak,betaLow)+ ...
        power_segment_integral(Wbreak,b,Wbreak,betaHigh);
end
fbar=f0*integral/(b-a);
end

function y=broken_powerlaw_eval(f0,betaLow,betaHigh,Wbreak,x)
y=zeros(size(x)); low=x<Wbreak;
y(low)=f0*(x(low)./Wbreak).^(-betaLow);
y(~low)=f0*(x(~low)./Wbreak).^(-betaHigh);
end

function y=extra_rew_eval(par,x,model)
if strcmp(model,'schechter')
    y=par(1)*(x./par(3)).^par(2).*exp(-x./par(3));
elseif strcmp(model,'power')
    y=par(1)*x.^(-par(2));
elseif strcmp(model,'exponential')
    y=par(1)*exp(par(2)*x);
else
    y=par(1)*(par(2)*exp(-x./par(3))+(1-par(2))*exp(-x./par(4)));
end
end

function value=power_segment_integral(a,b,Wbreak,beta)
if b<=a, value=0; return; end
x=[-0.9602898564975363;-0.7966664774136267;-0.5255324099163290; ...
   -0.1834346424956498; 0.1834346424956498; 0.5255324099163290; ...
    0.7966664774136267; 0.9602898564975363];
q=[0.1012285362903763;0.2223810344533745;0.3137066458778873; ...
   0.3626837833783620;0.3626837833783620;0.3137066458778873; ...
   0.2223810344533745;0.1012285362903763];
mid=0.5*(a+b); half=0.5*(b-a); w=mid+half*x;
value=half*sum(q.*(w./Wbreak).^(-beta));
end
