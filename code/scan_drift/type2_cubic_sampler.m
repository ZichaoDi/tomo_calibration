function [P,dP] = type2_cubic_sampler(drift,substeps)
% Catmull--Rom sampling of substep projections at nominal+drift.
% P maps dense projections to the measured grid; dP is dP/d(drift_i)
% row by row. The interpolation is continuously differentiable in drift
% inside the sampled range and piecewise continuously differentiable at knots.
[nTheta,nTau] = size(drift);
assert(substeps>=2 && substeps==round(substeps));
m = nTheta*nTau;
q = substeps*(repmat(0:nTau-1,nTheta,1)+drift);
k = floor(q(:));
t = q(:)-k;
t2 = t.*t;
t3 = t2.*t;
w = [-0.5*t+t2-0.5*t3, ...
     1-2.5*t2+1.5*t3, ...
     0.5*t+2*t2-1.5*t3, ...
     -0.5*t2+0.5*t3];
dw = substeps*[-0.5+2*t-1.5*t2, ...
          -5*t+4.5*t2, ...
          0.5+4*t-4.5*t2, ...
          -t+1.5*t2];
view = repmat((1:nTheta)',nTau,1);
row = repmat((1:m)',1,4);
column = view+nTheta*(k+[-1,0,1,2]);
valid = column>=1 & column<=substeps*m;
P = sparse(row(valid),column(valid),w(valid),m,substeps*m);
if nargout > 1
    dP = sparse(row(valid),column(valid),dw(valid),m,substeps*m);
end
end
