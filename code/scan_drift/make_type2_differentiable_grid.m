function Lgrid = make_type2_differentiable_grid(objectSize,nTheta,nTau,normalizer,substeps)
% Fixed ray matrices on an interleaved substep scan grid.
% All geometry changes are subsequently made through a differentiable
% sampling matrix rather than rebuilding the discrete ray intersections.
assert(substeps>=2 && substeps==round(substeps));
m = nTheta*nTau;
Lgrid = sparse(substeps*m,prod(objectSize));
for step = 0:substeps-1
    L = XTM_Tensor_XH(objectSize,nTheta,nTau, ...
        (step/substeps)*ones(nTheta,nTau))/normalizer;
    rows = reshape((1:nTheta)' + ...
        (0:nTau-1)*(substeps*nTheta)+step*nTheta,[],1);
    I = sparse(rows,(1:m)',1,substeps*m,m);
    Lgrid = Lgrid+I*L;
end
end
