function [drift,mu,info] = fit_type2_cubic_h1( ...
        y,fine,q,bound,oldDrift,oldProjection,noiseNorm,grid,innerLimit,angleFactor,observed)
% Nonlinear data fit on a dense grid of shifted line integrals.
% A scalar grid fixes mu. Multiple values use the same discrepancy rule
% as fit_type2_endpoint_h1_adaptive, with the cubic model in both terms.
% mu multiplies squared scan differences, mu*angleFactor angular ones.
if nargin<10; angleFactor=1; end
% Optional holdout mask. Only the data term is masked. The smoothness
% penalty still couples all offsets, including those in unmeasured gaps.
if nargin<11; observed=true(size(y)); end
assert(islogical(observed) && isequal(size(y),size(observed)) && any(observed(:)));
missing=find(~observed);
y(missing)=0;
oldProjection(missing)=0;
assert(isscalar(angleFactor) && isfinite(angleFactor) && angleFactor>0);
[nt,ns]=size(y);
assert(isequal(size(fine),[nt ns*q]) && q>=2 && q==round(q));
assert(isequal(size(oldDrift),size(y),size(oldProjection)));
assert(all(isfinite(fine(:))) && all(isfinite(y(:))) && isfinite(noiseNorm) && noiseNorm>=0);
grid=grid(:);
assert(~isempty(grid) && all(isfinite(grid) & grid>0) && all(diff(grid)>0));
assert(bound>0 && max(abs(oldDrift(:)))<=bound+1e-8);
assert(innerLimit>0 && innerLimit==round(innerLimit));
% Precompute Catmull-Rom coefficients. The constant padding has the
% same zero extension as type2_cubic_sampler, even during extrapolation.
pad=ceil(4*bound*q)+4;
f=[zeros(nt,pad),fine,zeros(nt,pad)];
a=f(:,1:end-3); b=f(:,2:end-2); c=f(:,3:end-1); d=f(:,4:end);
poly=struct('base',(1:nt)'+nt*(pad-1+q*(0:ns-1)), ...
    'nt',nt,'q',q,'a',b,'b',(c-a)/2,'c',a-2.5*b+2*c-d/2, ...
    'd',(-a+3*b-3*c+d)/2,'missing',missing);
atOld=sample(poly,oldDrift);
modelNorm=norm(atOld-oldProjection,'fro');
target=hypot(noiseNorm,modelNorm);
residuals=zeros(size(grid)); iterations=residuals;
best=Inf;
for j=1:numel(grid)
    [u,history]=solve(y,poly,grid(j),angleFactor,bound,innerLimit);
    residuals(j)=norm(sample(poly,u)-y,'fro');
    iterations(j)=numel(history)-1;
    distance=abs(residuals(j)-target);
    if distance<=best
        best=distance;
        selected=j;
        drift=u;
        chosenHistory=history;
    end
end
mu=grid(selected);
info=struct('mu',mu,'muAngle',mu*angleFactor,'muGrid',grid,'trialResiduals',residuals, ...
    'trialIterations',iterations,'noiseNorm',noiseNorm,'modelNorm',modelNorm, ...
    'target',target,'chosenResidual',residuals(selected), ...
    'oldPhysicalResidual',norm(oldProjection-y,'fro'), ...
    'bracketed',min(residuals)<=target && target<=max(residuals), ...
    'selectedIndex',selected,'maxTotalDrift',max(abs(drift(:))), ...
    'minScanStep',min(1+diff(drift,1,2),[],'all'), ...
    'objectiveHistory',chosenHistory);
end

function [s,ds]=sample(p,u)
v=p.q*u; k=floor(v); t=v-k; i=p.base+p.nt*k;
b=p.b(i); c=p.c(i); d=p.d(i);
s=p.a(i)+t.*(b+t.*(c+t.*d));
s(p.missing)=0;
if nargout>1
    ds=p.q*(b+t.*(2*c+3*t.*d));
    ds(p.missing)=0;
end
end

function [u,history]=solve(y,p,mu,angleFactor,bound,innerLimit)
% Projected accelerated gradient with backtracking and monotone restart.
% Each trial starts from zero, as in the fixed and adaptive endpoint fits.
u=zeros(size(y)); z=u; t=1;
history=zeros(innerLimit+1,1);
[initial,ds]=sample(p,u);
history(1)=0.5*sum((initial-y).^2,'all');
% Each unscaled first difference has squared operator norm at most 4.
L=max(ds(:).^2)+4*(1+angleFactor)*mu;
for k=1:innerLimit
    for attempt=1:2
        [prediction,ds]=sample(p,z);
        r=prediction-y;
        [value,g]=objective(r,z,mu,angleFactor);
        g=g+r.*ds;
        for backtrack=1:50
            next=max(-bound,min(bound,z-g/L));
            step=next-z;
            nextValue=objective(sample(p,next)-y,next,mu,angleFactor);
            model=value+sum(g(:).*step(:))+0.5*L*sum(step(:).^2);
            if nextValue<=model+1e-13*max(1,value); break; end
            L=2*L;
        end
        assert(nextValue<=model+1e-11*max(1,value),'Cubic backtracking failed.');
        if nextValue<=history(k)+1e-12*max(1,history(k)); break; end
        z=u; t=1;
    end
    assert(nextValue<=history(k)+1e-10*max(1,history(k)));
    history(k+1)=nextValue;
    change=next-u;
    u=next;
    if norm(change,'fro')<=1e-8*max(1,norm(u,'fro'))
        history=history(1:k+1);
        break;
    end
    tNext=(1+sqrt(1+4*t*t))/2;
    z=u+((t-1)/tNext)*change;
    t=tNext;
end
end

function [value,g]=objective(r,u,mu,angleFactor)
dy=diff(u,1,1); dx=diff(u,1,2);
value=0.5*(sum(r(:).^2)+mu*(angleFactor*sum(dy(:).^2)+sum(dx(:).^2)));
if nargout>1
    g=zeros(size(u));
    g(1:end-1,:)=-mu*angleFactor*dy;
    g(2:end,:)=g(2:end,:)+mu*angleFactor*dy;
    g(:,1:end-1)=g(:,1:end-1)-mu*dx;
    g(:,2:end)=g(:,2:end)+mu*dx;
end
end
