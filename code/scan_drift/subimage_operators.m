function [F,Ft]=subimage_operators(A,d,sz,exact)
W=cell(size(A));
[X,Y]=meshgrid(1:sz(2),1:sz(1)); M=prod(sz);
for j=1:numel(A)
    if exact
        if ~any(d(:,:,:,j),'all'); W{j}=speye(M);
        else; W{j}=subimage_cubic([],d(:,:,:,j)); end
        continue
    end
    x=X+d(:,:,1,j); y=Y+d(:,:,2,j);
    i=floor(x); h=floor(y); s=x-i; t=y-h;
    cols=[i(:),i(:)+1,i(:),i(:)+1]; rows=[h(:),h(:),h(:)+1,h(:)+1];
    v=[(1-s(:)).*(1-t(:)),s(:).*(1-t(:)),(1-s(:)).*t(:),s(:).*t(:)];
    keep=cols>=1 & cols<=sz(2) & rows>=1 & rows<=sz(1) & v~=0;
    r=repmat((1:M)',1,4);
    W{j}=sparse(r(keep),rows(keep)+(cols(keep)-1)*sz(1),v(keep),M,M);
end
F=@(x) project(A,W,x);
Ft=@(b) adjoint(A,W,b,sz);
end

function b=project(A,W,x)
b=zeros(size(A{1},1),numel(A));
for j=1:numel(A); b(:,j)=A{j}*(W{j}*x(:)); end
b=b(:);
end
function z=adjoint(A,W,b,sz)
b=reshape(b,[],numel(A)); z=zeros(prod(sz),1);
for j=1:numel(A); z=z+W{j}'*(A{j}'*b(:,j)); end
z=reshape(z,sz);
end
