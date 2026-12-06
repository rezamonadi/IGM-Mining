function [f0,betaLow,betaHigh,Wbreak,atBound] = fit_broken_powerlaw_mle(W,Wedges,effectivePath)
%FIT_BROKEN_POWERLAW_MLE Poisson-process MLE for a continuous broken power law.
% For W < Wbreak: f=f0*(W/Wbreak)^(-betaLow).
% For W >= Wbreak: f=f0*(W/Wbreak)^(-betaHigh).
% effectivePath is the completeness-weighted path in each W interval.

W=W(:); W=W(isfinite(W)&W>=Wedges(1)&W<=Wedges(end));
Wedges=Wedges(:); effectivePath=effectivePath(:);
f0=NaN; betaLow=NaN; betaHigh=NaN; Wbreak=NaN; atBound=false;
if numel(W)<5||numel(effectivePath)~=numel(Wedges)-1|| ...
        any(~isfinite(effectivePath))||any(effectivePath<0)||sum(effectivePath)<=0
    return
end

wlo=Wedges(1)+1e-5; whi=Wedges(end)-1e-5;
if whi<=wlo, return; end
wmid=sqrt(wlo*whi);
starts=[2 3 log(wmid); 1 3 log(min(1.0,whi)); ...
        3 1 log(min(1.0,whi)); 2 5 log(min(2.0,whi))];
starts(:,3)=max(log(wlo),min(log(whi),starts(:,3)));
options=optimset('Display','off','MaxIter',800,'MaxFunEvals',1800, ...
    'TolX',1e-7,'TolFun',1e-8);
best=Inf; bestX=[NaN NaN NaN];
for j=1:size(starts,1)
    [x,value]=fminsearch(@objective,starts(j,:),options);
    if isfinite(value)&&value<best
        best=value; bestX=x;
    end
end
if ~isfinite(best)||any(~isfinite(bestX)), return; end
betaLow=bestX(1); betaHigh=bestX(2); Wbreak=exp(bestX(3));
I=broken_integral(betaLow,betaHigh,Wbreak,Wedges,effectivePath);
f0=numel(W)/I;
if ~isfinite(f0)||f0<=0||~isfinite(I)||I<=0
    f0=NaN; betaLow=NaN; betaHigh=NaN; Wbreak=NaN;
    return
end
atBound=betaLow<=-4.99||betaLow>=9.99||betaHigh<=-4.99||betaHigh>=9.99|| ...
    Wbreak<=wlo+1e-3||Wbreak>=whi-1e-3;

    function value=objective(x)
        bl=x(1); bh=x(2); wb=exp(x(3));
        if any(~isfinite(x))||bl < -5||bl > 10||bh < -5||bh > 10|| ...
                ~isfinite(wb)||wb < wlo||wb > whi
            value=1e100; return
        end
        integral=broken_integral(bl,bh,wb,Wedges,effectivePath);
        logShape=broken_logshape(W,bl,bh,wb);
        if ~isfinite(integral)||integral<=0||any(~isfinite(logShape))
            value=1e100; return
        end
        value=numel(W)*log(integral)-sum(logShape);
    end
end

function I=broken_integral(betaLow,betaHigh,Wbreak,Wedges,effectivePath)
% Integrate the continuous shape against piecewise-constant effective path.
I=0;
for j=1:numel(effectivePath)
    if effectivePath(j)==0, continue; end
    a=Wedges(j); b=Wedges(j+1);
    if a<Wbreak
        I=I+effectivePath(j)*power_integral(a,min(b,Wbreak),Wbreak,betaLow);
    end
    if b>Wbreak
        I=I+effectivePath(j)*power_integral(max(a,Wbreak),b,Wbreak,betaHigh);
    end
end
end

function value=power_integral(a,b,Wbreak,beta)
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

function y=broken_logshape(W,betaLow,betaHigh,Wbreak)
y=zeros(size(W)); low=W<Wbreak;
y(low)=-betaLow*log(W(low)./Wbreak);
y(~low)=-betaHigh*log(W(~low)./Wbreak);
end
