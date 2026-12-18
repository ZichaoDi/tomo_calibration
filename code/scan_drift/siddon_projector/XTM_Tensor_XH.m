function [L,simulated] = XTM_Tensor_XH(WSz,NTheta,NTau,drift,W,n_delta,ind_cr,scanAnglesDeg,scanPitch)
% Continuous parallel-ray line-integral matrix on a Cartesian image grid.
% Compatible with the archived synthetic XTM_Tensor_XH geometry and row
% ordering. Each ray is clipped to the object and split at sorted grid
% crossings; its weights sum to the physical chord length.
if nargin < 4 || isempty(drift)
    drift = zeros(NTheta,NTau);
elseif isscalar(drift)
    drift = repmat(drift,NTheta,NTau);
elseif isvector(drift) && numel(drift) == NTheta
    drift = repmat(drift(:),1,NTau);
elseif isvector(drift) && numel(drift) == NTau
    drift = repmat(drift(:)',NTheta,1);
else
    assert(isequal(size(drift),[NTheta,NTau]));
end
if nargin >= 6 && ~isempty(n_delta) && n_delta ~= 0
    error('Siddon projector does not support center-of-rotation perturbations.');
end
if nargin >= 7 && ~isempty(ind_cr) && ind_cr ~= 1
    error('Siddon projector does not support center-of-rotation perturbations.');
end
if nargin >= 8 && ~isempty(scanAnglesDeg)
    theta = deg2rad(scanAnglesDeg(:));
    assert(numel(theta)==NTheta);
else
    theta = (0:NTheta-1)'*pi/NTheta;
end
Ny = WSz(1);
Nx = WSz(2);
dx = 0.02/Nx;
dy = dx;
if nargin >= 9 && ~isempty(scanPitch)
    scanDx = scanPitch;
    assert(isfinite(scanDx) && scanDx > 0);
else
    scanDx = dx;
end
xmin = -0.01;
xmax = 0.01;
ymin = -Ny*dy/2;
ymax = Ny*dy/2;
xGrid = xmin+(0:Nx)'*dx;
yGrid = ymin+(0:Ny)'*dy;
nRays = NTheta*NTau;
capacity = nRays*(Nx+Ny+2);
ii = zeros(capacity,1);
jj = zeros(capacity,1);
vv = zeros(capacity,1);
used = 0;
for scan = 1:NTau
    nominal = (scan-(NTau+1)/2)*scanDx;
    for view = 1:NTheta
        angle = theta(view);
        vx = cos(angle);
        vy = -sin(angle);
        normalX = sin(angle);
        normalY = cos(angle);
        offset = nominal+drift(view,scan)*scanDx;
        ox = offset*normalX;
        oy = offset*normalY;
        [entry,exit] = clipRay(ox,oy,vx,vy,xmin,xmax,ymin,ymax);
        if exit <= entry
            continue;
        end
        if abs(vx) > 1e-14
            sx = (xGrid-ox)/vx;
            sx = sx(sx > entry & sx < exit);
        else
            sx = [];
        end
        if abs(vy) > 1e-14
            sy = (yGrid-oy)/vy;
            sy = sy(sy > entry & sy < exit);
        else
            sy = [];
        end
        cuts = sort([entry;sx;sy;exit]);
        % A ray through a grid vertex produces the same crossing twice.
        % Collapse only roundoff-scale duplicates; segment lengths still
        % sum to the clipped ray's exact chord.
        tolerance = 1e-11*dx;
        cuts = cuts([true;diff(cuts)>tolerance]);
        lengths = diff(cuts);
        mid = (cuts(1:end-1)+cuts(2:end))/2;
        xmid = ox+mid*vx;
        ymid = oy+mid*vy;
        ix = min(Nx,max(1,floor((xmid-xmin)/dx)+1));
        iy = min(Ny,max(1,floor((ymid-ymin)/dy)+1));
        count = numel(lengths);
        assert(used+count <= capacity);
        slot = used+(1:count);
        ii(slot) = view+(scan-1)*NTheta;
        jj(slot) = iy+(ix-1)*Ny;
        vv(slot) = lengths;
        used = used+count;
    end
end
L = sparse(ii(1:used),jj(1:used),vv(1:used),nRays,Ny*Nx);
if nargout > 1
    if nargin >= 5 && ~isempty(W)
        simulated = exp(-reshape(L*W(:),NTheta,NTau));
    else
        simulated = [];
    end
end
end

function [entry,exit] = clipRay(ox,oy,vx,vy,xmin,xmax,ymin,ymax)
if abs(vx) < 1e-14
    if ox < xmin || ox > xmax
        entry = 1; exit = 0; return;
    end
    sx0 = -inf; sx1 = inf;
else
    sx = [(xmin-ox)/vx,(xmax-ox)/vx];
    sx0 = min(sx); sx1 = max(sx);
end
if abs(vy) < 1e-14
    if oy < ymin || oy > ymax
        entry = 1; exit = 0; return;
    end
    sy0 = -inf; sy1 = inf;
else
    sy = [(ymin-oy)/vy,(ymax-oy)/vy];
    sy0 = min(sy); sy1 = max(sy);
end
entry = max(sx0,sy0);
exit = min(sx1,sy1);
end
