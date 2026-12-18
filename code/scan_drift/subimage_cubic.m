function [z,gx,gy]=subimage_cubic(x,d)
% Zero-extended Catmull-Rom image pull. Empty x requests the sparse
% linear map for the reconstruction, with its exact transpose.
[m,n,~]=size(d); M=m*n;
[X,Y]=meshgrid(1:n,1:m);
a=X+d(:,:,1); b=Y+d(:,:,2);
c=floor(a); r=floor(b);
[wx,dx]=weights(a(:)-c(:)); [wy,dy]=weights(b(:)-r(:));
if isempty(x)
    cols=zeros(M,16); vals=cols;
else
    z=zeros(M,1); gx=z; gy=z;
end
for i=1:4
    u=c(:)+i-2;
    for j=1:4
        v=r(:)+j-2;
        mask=(u>=1 & u<=n & v>=1 & v<=m);
        idx=v+(u-1)*m; idx(~mask)=1;
        if isempty(x)
            k=4*(i-1)+j; cols(:,k)=idx; vals(:,k)=wx(:,i).*wy(:,j).*mask;
        else
            a=x(idx).*mask;
            z=z+a.*wx(:,i).*wy(:,j);
            if nargout>1
                gx=gx+a.*dx(:,i).*wy(:,j); gy=gy+a.*wx(:,i).*dy(:,j);
            end
        end
    end
end
if isempty(x)
    z=sparse(repmat((1:M)',16,1),cols(:),vals(:),M,M);
else
    z=reshape(z,m,n); gx=reshape(gx,m,n); gy=reshape(gy,m,n);
end
end
function [w,dw]=weights(t)
s=t.^2; h=s.*t;
w=[-.5*t+s-.5*h,1-2.5*s+1.5*h,.5*t+2*s-1.5*h,-.5*s+.5*h];
dw=[-.5+2*t-1.5*s,-5*t+4.5*s,.5+4*t-4.5*s,-t+1.5*s];
end
