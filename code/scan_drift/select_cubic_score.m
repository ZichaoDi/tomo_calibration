function [u,m,info]=select_cubic_score(y,fine,q,B,old,pred,eta,prev,limits,iters)
% Test the residual projected through the frozen displacement Jacobian.
% Only the parameter criterion changes. The actual cubics, objective and
% zero-start inner solver are shared with the ordinary discrepancy rule.
assert(eta>0 && limits(1)>0 && limits(1)<=prev && prev<=limits(2));
[~,P]=type2_cubic_sampler(old,q);
d=P*fine(:);
scale=norm(d)/sqrt(numel(d));
if scale==0; weight=zeros(size(d)); else; weight=d/scale; end
tol=1e-5*eta; cap=6;
trials=nan(cap,6); n=0; best=Inf; chosen=0; u=[]; u0=[]; m=prev;
bracket=false;
test(prev);
if scale==0
    status='zero_slope';
elseif best<=tol
    status='matched';
else
    % Try the usual direction first, then the other limit if necessary.
    % Weighted residuals need not be monotone even for exact minimizers.
    edges=limits;
    if trials(1,6)<eta; edges=fliplr(edges); end
    status='unbracketed';
    for edge=edges
        if edge==prev; continue; end
        test(edge);
        if best<=tol; status='matched'; break; end
        if (trials(1,6)-eta)*(trials(n,6)-eta)<0
            bracket=true; break
        end
    end
    if bracket
        a=1; b=n; status='budget';
        while n<cap
            l=log(trials(a,1)); h=log(trials(b,1));
            s=l+(h-l)*(eta-trials(a,6))/(trials(b,6)-trials(a,6));
            if ~(min(l,h)<s && s<max(l,h)) || any(trials(1:n,1)==exp(s))
                s=(l+h)/2;
            end
            if ~(min(l,h)<s && s<max(l,h)); status='precision'; break; end
            test(exp(s));
            if best<=tol; status='matched'; break; end
            if (trials(n,6)-eta)*(trials(a,6)-eta)>0; a=n; else; b=n; end
        end
    elseif ~strcmp(status,'matched')
        chosen=1; m=prev; u=u0;
    end
end
info=struct('trials',trials(1:n,:),'zero',norm(fine(:,1:q:end)-y,'fro'),...
    'eta',eta,'prev',prev,'chosen',chosen,'status',status,'bracket',bracket,...
    'rho',trials(chosen,2),'mu',m,'slopeRms',scale,'weighted',trials(chosen,6),...
    'directWeighted',NaN,'effectiveRays',sum(weight.^2)^2/max(eps,sum(weight.^4)));
    function test(t)
        [v,~,g]=fit_type2_cubic_h1(y,fine,q,B,old,pred,eta,t,iters,1);
        residual=type2_cubic_sampler(v,q)*fine(:)-y(:);
        value=norm(weight.*residual);
        assert(abs(norm(residual)-g.chosenResidual)<1e-9);
        n=n+1;
        trials(n,:)=[t,g.chosenResidual,g.trialIterations,g.modelNorm,g.minScanStep,value];
        if n==1; u0=v; end
        if abs(value-eta)<best
            best=abs(value-eta); chosen=n; u=v; m=t;
        end
    end
end
