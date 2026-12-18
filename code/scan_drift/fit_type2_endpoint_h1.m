function [drift,objectiveHistory] = fit_type2_endpoint_h1(measured,endpointMinus,endpointPlus,maxDrift,mu,initialDrift,innerLimit,stableStep)
% Fit the same independent endpoint offsets as fit_type2_endpoint_secant,
% replacing isotropic TV by squared first differences on the same grid.
% stableStep is retained only for a compatible calling signature.
assert(isequal(size(measured),size(endpointMinus),size(endpointPlus)));
assert(maxDrift > 0 && mu >= 0);
if nargin < 7 || isempty(innerLimit); innerLimit = 250; end
assert(isscalar(innerLimit) && isfinite(innerLimit) && ...
       innerLimit>=1 && innerLimit==round(innerLimit));
if nargin < 8; stableStep = true; end %#ok<NASGU>

slope = (endpointPlus-endpointMinus)/(2*maxDrift);
target = measured-(endpointPlus+endpointMinus)/2;
assert(all(isfinite(slope(:))) && all(isfinite(target(:))));
if nargin < 6 || isempty(initialDrift)
    drift = zeros(size(measured));
else
    assert(isequal(size(initialDrift),size(measured)) && ...
           all(isfinite(initialDrift(:))) && ...
           max(abs(initialDrift(:)))<=maxDrift+1e-7);
    drift = initialDrift;
end

% For forward differences on both axes, ||D' D||_2 <= 8.
L = max(slope(:).^2)+8*mu;
assert(isfinite(L) && L>0);
z = drift;
t = 1;
objectiveHistory = nan(innerLimit+1,1);
objectiveHistory(1) = objective(drift,slope,target,mu);
for k = 1:innerLimit
    candidate = max(-maxDrift,min(maxDrift,z-gradient(z,slope,target,mu)/L));
    value = objective(candidate,slope,target,mu);
    if value > objectiveHistory(k)+1e-12
        % Restart acceleration if its extrapolate increases the objective.
        z = drift;
        t = 1;
        candidate = max(-maxDrift,min(maxDrift, ...
                        drift-gradient(drift,slope,target,mu)/L));
        value = objective(candidate,slope,target,mu);
    end
    assert(value<=objectiveHistory(k)+1e-9);
    objectiveHistory(k+1) = value;
    old = drift;
    drift = candidate;
    tNext = (1+sqrt(1+4*t*t))/2;
    z = drift+((t-1)/tNext)*(drift-old);
    t = tNext;
    if norm(drift(:)-old(:)) <= 1e-8*max(1,norm(old(:)))
        objectiveHistory = objectiveHistory(1:k+1);
        break;
    end
end
assert(all(isfinite(drift(:))) && max(abs(drift(:)))<=maxDrift+1e-7);
end

function value = objective(u,slope,target,mu)
r = slope.*u-target;
dy = diff(u,1,1);
dx = diff(u,1,2);
value = 0.5*sum(r(:).^2)+0.5*mu*(sum(dy(:).^2)+sum(dx(:).^2));
end

function grad = gradient(u,slope,target,mu)
grad = slope.*(slope.*u-target);
dy = diff(u,1,1);
dx = diff(u,1,2);
grad(1:end-1,:) = grad(1:end-1,:)-mu*dy;
grad(2:end,:) = grad(2:end,:)+mu*dy;
grad(:,1:end-1) = grad(:,1:end-1)-mu*dx;
grad(:,2:end) = grad(:,2:end)+mu*dx;
end
