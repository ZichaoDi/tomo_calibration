function result=run_variational_alignment(scan)
% Joint nonnegative TV and image registration. The image and the warps
% share one data loss. The image penalty is updated between outer rounds.
sz=scan.objectSize; G=scan.G; groups=scan.groups; eta=scan.eta; T=scan.T;
y=scan.y; [nt,ns]=size(y); K=10;
% Regroup consecutive views without changing the acquisition.
assert(G>=2 && isequal(size(groups),[nt/G G]))
assert(isequal(sort(double(groups(:))),(1:nt)') && sz(1)==sz(2) && mod(sz(1),16)==0)
index=reshape(1:numel(y),nt,ns); idx=zeros(numel(y)/G,G);
A=scan.nominal;
B=cell(1,G); L=zeros(G,1);
for j=1:G
    idx(:,j)=reshape(index(groups(:,j),:),[],1);
    B{j}=A(idx(:,j),:);
    L(j)=norm(B{j},1)*norm(B{j},inf);
end
b=reshape(y(idx),[],1); assert(isequal(sort(idx(:)),(1:numel(y))'));
% Tensor-product linear interpolation of control displacements.
% Values between sites are continuous. No Ray-specific shift is fitted.
n=1+sz(1)/16; p=n*n; M=prod(sz);
v=linspace(1,n,sz(1))'; left=min(floor(v),n-1); s=v-left;
H=sparse(repmat((1:sz(1))',2,1),[left;left+1],[1-s;s],sz(1),n);
P=kron(H,H); assert(norm(P*ones(p,1)-1)<1e-12)
D1=diff(speye(n),1,1); Dgrid=[kron(speye(n),D1);kron(D1,speye(n))];
Qx=kron(speye(2),Dgrid'*Dgrid);
pre=decomposition(Qx+speye(2*p),'chol');
% r is the rank of the spatial penalty on the mean-zero coefficient space.
r=2*(p-1)*(G-1); sigma2=eta^2/numel(y);
S0=2*G*size(Dgrid,1)*(1/8)^2;
% Optional nested time subspaces. G and the objective are always defined
% on the finest time grid, so a split preserves predictions and roughness.
levels=G*ones(1,K); temporal=false;
if isfield(scan,'levels')
    levels=scan.levels(:)';
    assert(numel(levels)==K && levels(end)==G && all(levels>=2) && ...
        all(mod(levels(2:end),levels(1:end-1))==0))
    temporal=scan.temporal;
end
if temporal
    % Compare first differences per unit length on normalized axes.
    % No artificial edge between the last and the first group.
    Dt=diff(speye(G),1,1)*(G/(n-1));
    Qt=Dt'*Dt;
    Q=@(v) Qx*v+v*Qt;
    r=2*p*(G-1);
    S0=S0+2*p*(G-1)*(1/8)^2;
else
    Q=@(v) Qx*v;
end
mu0=r*sigma2/S0;
penalty=@(S) .5*r*sigma2*log1p(S/S0);
update=@(S) mu0/(1+S/S0);
ops={'xSz',sz,'regFun','TV','isNonNegative',1,'xGT',[],'maxSVDofA',1e-4,'verbose',false};
x=zeros(sz); w=x; c=zeros(2*p,G); l=scan.lambda0;
d=expand(c,P,sz,G);
[F,Ft]=subimage_operators(B,d,sz,true);
rng(441,'twister'); xt=randn(sz); bt=randn(size(b)); nominal=A*xt(:);
assert(norm(F(xt)-nominal(idx(:)))<1e-10); clear A;
history=zeros(K,23); C=zeros(2*p,G,K); images=zeros([sz K]);
derivative=nan(K,1); adjoint=nan(K+1,1); adjoint(1)=checkadj(F,Ft,xt,bt);
for k=1:K
    width=G/levels(k);
    if width==1
        project=@(v) v-mean(v,2);
    else
        % The search direction is shared within each parent block.
        R=kron(speye(levels(k)),ones(width)/width);
        project=@(v) (v-mean(v,2))*R;
    end
    assert(norm(c-project(c),'fro')<1e-9)
    alpha=NaN; beta=NaN;
    if k>1
        w=solveTwist('b',b,'AFun',F,'AtFun',Ft,'x0',w,'regWt',1e-15,...
             'tolA',1e-4,'maxIterA',500,ops{:});
        alpha=norm(F(w)-b); beta=norm(F(x)-b);
        if abs(beta-alpha)>1e-12*norm(b)
            candidate=abs((T(k)-alpha)/(beta-alpha))*l;
            if isfinite(candidate) && candidate>0; l=candidate; end
        end
    end
    [x,~,obj]=solveTwist('b',b,'AFun',F,'AtFun',Ft,'x0',x,'regWt',l,...
        'tolA',1e-4,'maxIterA',500,ops{:});
    assert(obj(end)<=obj(1)+1e-10)
    images(:,:,k)=x;
    residual=reshape(b-F(x),[],G); raw=norm(residual,'fro');
    tv=TVnorm3D(x,[],'isotropic'); assert(abs(obj(end)-.5*raw^2-l*tv)<1e-8)
    Sold=roughness(c,Q); mu=update(Sold);
    % An intermediate Landweber image per group, plus the exact local
    % measurement curvature for registration of the reference to it.
    gx=zeros(M,G); gy=gx; intermediate=gx; current=gx; rhs=zeros(size(c));
    for j=1:G
        [z,dx,dy]=subimage_cubic(x,d(:,:,:,j));
        current(:,j)=z(:);
        intermediate(:,j)=z(:)+B{j}'*residual(:,j)/L(j);
        h=L(j)*(intermediate(:,j)-current(:,j));
        gx(:,j)=dx(:); gy(:,j)=dy(:);
        rhs(:,j)=[P'*(dx(:).*h); P'*(dy(:).*h)];
    end
    rhs=project(rhs-mu*Q(c));
    [u,cg]=direction(rhs,gx,gy,B,P,Q,mu,pre,project);
    assert(sum(u.*rhs,'all')>=-1e-12)
    du=expand(u,P,sz,G); scale=max(1,max(sqrt(sum(du.^2,3)),[],'all'));
    u=u/scale; du=du/scale;
    slope=sum(u.*rhs,'all');
    if any(k==[1 5 10])
        h=1e-5;
        fp=data_loss(B,x,d+h*du,b)+penalty(roughness(c+h*u,Q));
        fm=data_loss(B,x,d-h*du,b)+penalty(roughness(c-h*u,Q));
        derivative(k)=abs((fp-fm)/(2*h)+slope)/max(1e-9,abs(slope));
        assert(derivative(k)<1e-3 || (abs((fp-fm)/2+h*slope)<1e-11*max([1 fp fm])),'Joint energy derivative test failed')
    end
    % Armijo decrease for the quadratic tangent majorant of the penalty.
    before=.5*raw^2+.5*mu*Sold; step=0; after=before;
    for t=2.^(0:-1:-10)
        candidate=c+t*u; trial=expand(candidate,P,sz,G);
        if max(sqrt(sum(trial.^2,3)),[],'all')>4 || jac(trial)<=0; continue; end
        value=data_loss(B,x,trial,b)+.5*mu*roughness(candidate,Q);
        if value <= before-1e-4*t*slope
            d=trial; c=candidate; step=t; after=value; break
        end
    end
    assert(max(abs(mean(c,2)))<1e-10)
    [F,Ft]=subimage_operators(B,d,sz,true); adjoint(k+1)=checkadj(F,Ft,xt,bt);
    S=roughness(c,Q); post=norm(F(x)-b);
    assert(abs(.5*post^2+.5*mu*S-after)<1e-9)
    J0=obj(1)+penalty(Sold); Jx=obj(end)+penalty(Sold); Jd=.5*post^2+l*tv+penalty(S);
    assert(Jd<=Jx+1e-9 && Jx<=J0+1e-9)
    C(:,:,k)=c;
    history(k,:)=[l mu alpha beta T(k) numel(obj)-1 raw post Sold S tv step ...
        sqrt(mean(sum(d.^2,3),'all')) jac(d) J0 Jx Jd before after cg slope update(S) ...
        max(sqrt(sum(d.^2,3)),[],'all')];
end
[img,~,obj]=solveTwist('b',b,'AFun',F,'AtFun',Ft,'x0',x,'regWt',l,...
    'tolA',1e-8,'maxIterA',500,ops{:});
assert(obj(end)<=obj(1)+1e-10)
finalIter=numel(obj)-1;
matchedLambda=scan.matchedLambda;
[matched,~,obj]=solveTwist('b',b,'AFun',F,'AtFun',Ft,'x0',zeros(sz),'regWt',matchedLambda,...
    'minIterA',120,'maxIterA',120,'tolA',1e-12,ops{:});
assert(numel(obj)==121)
result=struct('img',img,'matched',matched,'history',history,'C',C,'d',d,...
    'S0',S0,'mu0',mu0,'derivative',derivative,'adjoint',adjoint,'finalIter',finalIter,...
    'lambda',history(:,1),'mu',history(:,2),'images',images);
result.forward=@(v) restore_order(F(v),idx,nt,ns);
end

function y=restore_order(b,idx,nt,ns)
y=zeros(nt,ns); y(idx(:))=b;
end

function val=roughness(c,Q)
val=sum(c.*Q(c),'all');
end
function d=expand(c,P,sz,G)
d=reshape(P*reshape(c,[],2*G),[sz 2 G]);
end
function [u,iter]=direction(rhs,gx,gy,B,P,Q,mu,pre,project)
% Projected preconditioned CG for the Gauss-Newton step.
G=numel(B); p=size(P,2); u=zeros(size(rhs)); a=rhs;
z=project(pre\a); v=z; az=sum(a.*z,'all');
for iter=1:12
    if az<=0; break; end
    vx=P*v(1:p,:); vy=P*v(p+1:end,:);
    f=gx.*vx+gy.*vy;
    for j=1:G; f(:,j)=B{j}'*(B{j}*f(:,j)); end
    Hv=project([P'*(gx.*f);P'*(gy.*f)]+mu*Q(v));
    den=sum(v.*Hv,'all');
    if den<=0; break; end
    u=u+(az/den)*v; a=a-(az/den)*Hv;
    if norm(a,'fro')<=1e-3*norm(rhs,'fro'); break; end
    z=project(pre\a); next=sum(a.*z,'all');
    v=z+(next/az)*v; az=next;
end
u=project(u);
end
function val=data_loss(B,x,d,b)
b=reshape(b,[],numel(B)); val=0;
for j=1:numel(B)
    v=subimage_cubic(x,d(:,:,:,j));
    e=B{j}*v(:)-b(:,j); val=val+.5*(e'*e);
end
end
function m=jac(d)
m=Inf;
for j=1:size(d,4)
    [xx,xy]=gradient(d(:,:,1,j)); [yx,yy]=gradient(d(:,:,2,j));
    m=min(m,min((1+xx).*(1+yy)-xy.*yx,[],'all'));
end
end
function e=checkadj(F,Ft,x,b)
a=F(x)'*b; z=Ft(b); c=x(:)'*z(:);
e=abs(a-c)/max([1 abs(a) abs(c)]); assert(e<1e-10)
end
