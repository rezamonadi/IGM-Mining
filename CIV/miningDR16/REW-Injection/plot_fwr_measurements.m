function plot_fwr_measurements(resultFile,outputDir)
% Plot the saved completeness-corrected measurements without model curves.
if nargin<2, outputDir=fileparts(resultFile); end
S=load(resultFile,'Wedges','W50','W_fit_max','zFitRanges','nFitPanelAbsorbers', ...
    'fC_z','fCPoisson','p_threshold','jackSigma');
nPanels=size(S.zFitRanges,1); nW=numel(S.Wedges)-1;
centers=0.5*(S.Wedges(1:end-1)+S.Wedges(2:end));
show=S.Wedges(1:end-1)>=S.W50;
med=reshape(median(S.fC_z,1,'omitnan'),nW,nPanels);
lo=reshape(prctile(S.fC_z,16,1),nW,nPanels);
hi=reshape(prctile(S.fC_z,84,1),nW,nPanels);
errLo=sqrt(max(0,med-lo).^2+S.fCPoisson.^2);
errHi=sqrt(max(0,hi-med).^2+S.fCPoisson.^2);
if isfield(S,'jackSigma')
    errLo=sqrt(errLo.^2+S.jackSigma.^2);
    errHi=sqrt(errHi.^2+S.jackSigma.^2);
end
fig=figure('Color','w','Position',[80 80 1800 1350]);
cols=ceil(sqrt(nPanels)); rows=ceil(nPanels/cols);
layout=tiledlayout(fig,rows,cols,'TileSpacing','compact','Padding','compact');
for p=1:nPanels
    ax=nexttile(layout); hold(ax,'on'); box(ax,'on');
    errorbar(ax,centers(show),med(show,p),errLo(show,p),errHi(show,p), ...
        'o','Color',[0.12 0.42 0.78],'MarkerFaceColor',[0.12 0.42 0.78], ...
        'MarkerSize',4,'LineStyle','none','LineWidth',1,'CapSize',4);
    set(ax,'YScale','log'); xlim(ax,[S.W50 S.Wedges(end)]);
    title(ax,sprintf('$%.3f \\leq z_{\\rm CIV} < %.3f$', ...
        S.zFitRanges(p,1),S.zFitRanges(p,2)),'Interpreter','latex','FontSize',9);
    xlabel(ax,'W_{r,1548} [A]','FontSize',8); ylabel(ax,'f(W_r)','FontSize',8);
    text(ax,0.97,0.97,sprintf('$N=%d$',S.nFitPanelAbsorbers(p)), ...
        'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top', ...
        'Interpreter','latex','FontSize',7);
end
title(layout,sprintf('S/N > 3, p_{CIV} > %.2f, W_r\\geq%.2f A',S.p_threshold,S.W50));
exportgraphics(fig,fullfile(outputDir,'fWr_by_redshift_measurements.png'),'Resolution',300);
exportgraphics(fig,fullfile(outputDir,'fWr_by_redshift_measurements.pdf'),'ContentType','vector');
close(fig);
end
