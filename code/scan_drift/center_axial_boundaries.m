function fine = center_axial_boundaries(fine,q)
% With even detector count, a half-step shift on an axis crosses an
% interface between pixel columns or rows. Use the mean of the two
% one-sided limits at the interface for the continuous cubic surrogate.
[nt,nfine]=size(fine);
assert(mod(nfine,q)==0);
if mod(q,2) || mod(nfine/q,2); return; end
axes=1;
if mod(nt,2)==0; axes=[1,nt/2+1]; end
centers=fine(axes,1:q:end);
right=[centers(:,2:end),zeros(numel(axes),1)];
fine(axes,1+q/2:q:end)=(centers+right)/2;
end
