function [par,atBound] = fit_extra_rew_model(W,edges,path,model)
% Profile the normalization in a completeness-weighted Poisson likelihood.
W=W(:); edges=edges(:); path=path(:); par=nan(1,4); atBound=false;
W=W(isfinite(W)&W>=edges(1)&W<edges(end));
if numel(W)<5||any(~isfinite(path))||any(path<=0), return; end
xq=[-0.9602898564975363 -0.7966664774136267 -0.5255324099163290 -0.1834346424956498 0.1834346424956498 0.5255324099163290 0.7966664774136267 0.9602898564975363];
q=[0.1012285362903763 0.2223810344533745 0.3137066458778873 0.3626837833783620 0.3626837833783620 0.3137066458778873 0.2223810344533745 0.1012285362903763];
mid=(edges(1:end-1)+edges(2:end))/2; half=diff(edges)/2;
grid=mid+half.*xq; quad=path.*half.*q;
if strcmp(model,'power')||strcmp(model,'exponential')
    % f(W)=A*(W/1 A)^(-beta), or Cooksey's f(W)=A*exp(alpha*W).
    if strcmp(model,'power'), bounds=[-5 10]; else, bounds=[-20 5]; end
    [slope,val,flag]=fminbnd(@single_objective,bounds(1),bounds(2), ...
        optimset('Display','off','TolX',1e-8));
    if flag<=0||~isfinite(val), return; end
    if strcmp(model,'power'), shape=grid.^(-slope); else, shape=exp(slope*grid); end
    norm=sum(quad.*shape,'all');
    if isfinite(norm)&&norm>0
        par(1:2)=[numel(W)/norm slope];
        atBound=slope-bounds(1)<.01||bounds(2)-slope<.01;
    end
    return
end
if strcmp(model,'schechter')
    starts=[-1 log(.5); 0 log(1); -2 log(2)];
else
    starts=[log(.2) log(.8) 0; log(.4) log(1.5) -2; log(.15) log(.4) 2];
end
options=optimset('Display','off','MaxIter',700,'MaxFunEvals',1400);
best=inf; xbest=[];
for j=1:size(starts,1)
    [x,val,flag]=fminsearch(@objective,starts(j,:),options);
    if flag>0&&isfinite(val)&&val<best, best=val; xbest=x; end
end
if isempty(xbest), return; end
if strcmp(model,'schechter')
    alpha=xbest(1); ws=exp(xbest(2)); shape=(grid./ws).^alpha.*exp(-grid./ws);
    norm=sum(quad.*shape,'all'); par(1:3)=[numel(W)/norm alpha ws];
    atBound=abs(alpha)>7.95||ws<.051||ws>19.9;
else
    t1=exp(xbest(1)); t2=t1+exp(xbest(2)); mix=1/(1+exp(-xbest(3)));
    shape=mix*exp(-grid/t1)+(1-mix)*exp(-grid/t2);
    norm=sum(quad.*shape,'all'); par=[numel(W)/norm mix t1 t2];
    atBound=t1<.021||t2>19.9||mix<.001||mix>.999;
end
if any(~isfinite(par(1:3)))||par(1)<=0, par(:)=NaN; end
    function value=objective(x)
        value=1e100;
        if any(~isfinite(x)), return; end
        if strcmp(model,'schechter')
            a=x(1); t=exp(x(2));
            if abs(a)>8||t<.05||t>20, return; end
            logshape=a*log(W/t)-W/t;
            shape=(grid./t).^a.*exp(-grid./t);
        else
            t=exp(x(1)); u=t+exp(x(2)); m=1/(1+exp(-x(3)));
            if t<.02||u>20||abs(x(3))>12, return; end
            logshape=log(m*exp(-W/t)+(1-m)*exp(-W/u));
            shape=m*exp(-grid/t)+(1-m)*exp(-grid/u);
        end
        integ=sum(quad.*shape,'all');
        if isfinite(integ)&&integ>0&&all(isfinite(logshape))
            value=numel(W)*log(integ)-sum(logshape);
        end
    end
    function value=single_objective(slope)
        if strcmp(model,'power')
            logshape=-slope*log(W); shape=grid.^(-slope);
        else
            logshape=slope*W; shape=exp(slope*grid);
        end
        integ=sum(quad.*shape,'all');
        if ~isfinite(integ)||integ<=0, value=Inf; return; end
        value=numel(W)*log(integ)-sum(logshape);
    end
end
