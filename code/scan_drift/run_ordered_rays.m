function run_ordered_rays(ids,workers,variants)
% Nested piecewise-linear shift surfaces on chronological view x scan position.
% Compare 3->5->9 with a direct 9 x 9 fit under identical budgets and weights.
here=fileparts(mfilename('fullpath'));root=fullfile(here,'single_image_smooth256');
old=fullfile(root,'adaptive_grid');out=fullfile(root,'time_refinement','rays');
if ~isfolder(out);mkdir(out);end
if nargin<1 || isempty(ids)
    jobs=readtable(fullfile(old,'design.csv'));
    ids=jobs.id(jobs.noise==2 & jobs.order==1);
end
if nargin<2;workers=1;end
if nargin<3;variants={'nested','fine','time','position'};end
if workers>1
    if isempty(gcp('nocreate'));parpool('Processes',workers);end
    % A small number of batches amortizes nominal projector initialization.
    parfor w=1:min(workers,numel(ids))
        run_ordered_rays(ids(w:workers:end),1,variants)
    end
    return
end
src=fullfile(here,'..','XH201202');
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'));
addpath(here,'-begin');addpath(fullfile(here,'siddon_projector'),'-begin');
D=load(fullfile(old,'inputs.mat'),'normalizer');
nt=0; q=4; grid=cell(1,q);sz=[64 64];
for id=ids(:)'
    r=load(fullfile(old,sprintf('pair_%03d.mat',id)));
    t=load(fullfile(old,'noise_tv',sprintf('tv_%03d.mat',id)),'id','weight');
    assert(id==r.id && id==t.id)
    if nt~=size(r.y,1)
        [nt,ns]=size(r.y);
        ray=@(u)XTM_Tensor_XH(sz,nt,ns,u)/D.normalizer;
        for h=1:q;grid{h}=ray((h-1)/q);end
    end
    order=r.groups(:);
    assert(isequal(sort(order),(1:nt)'))
    weight=t.weight;
    for z=1:numel(variants)
        variant=variants{z};
        assert(ismember(variant,{'nested','fine','time','position'}))
        dst=fullfile(out,sprintf('id%03d_%s.mat',id,variant));
        if isfile(dst);continue;end
        timer=tic;
        [f,A]=fit(r.y,order,r.eta,r.T,weight,grid,ray,sz,variant);
        seconds=toc(timer);
        assert(norm(f.images(:,:,1)-r.base.images(:,:,1),'fro')<1e-5)
        sc=@(v)[scan_psnr(v,r.truth) ssim(v,r.truth) norm(A*v(:)-r.y(:))/norm(r.y(:))];
        warm=sc(f.img);common=sc(f.matched);transfer=reshape(A*r.truth(:),nt,ns);
        tmp=[dst '.part.mat'];
        save(tmp,'f','id','variant','order','seconds','weight','warm','common','transfer','-v7')
        movefile(tmp,dst)
        fprintf('id %d v%d %s %.2fs PSNR %.3f SSIM %.4f common %.3f\n',id,nt,variant,seconds,warm(1),warm(2),common(1))
    end
end
end

function H=hats(m,n)
% m data locations from n nodal values on the unit interval.
H=sparse(max(0,1-abs(linspace(0,n-1,m)'-(0:n-1))));
assert(norm(full(sum(H,2))-1)<1e-12)
end

function [f,A]=fit(y,order,eta,T,weight,grid,ray,sz,variant)
[nt,ns]=size(y);b=y(:);q=numel(grid); n=9;
stages=[3 3 3 5 5 5 9 9 9 9];
levels=n*ones(1,10);scanLevels=levels;
if ismember(variant,{'nested','time'});levels=stages;end
if ismember(variant,{'nested','position'});scanLevels=stages;end
% c is always stored on the final lattice. Each prolongation reproduces
% the previous surface exactly before adding a correction.
H=hats(nt,n);H(order,:)=H;
B=kron(hats(ns,n),H);
E=diff(speye(n),1,1);D=[kron(speye(n),E);kron(E,speye(n))];
Q=D'*D; S0=size(D,1)*(1/8)^2; scale=(n^2-1)*eta^2/numel(y);
l=1e-5*nt/90; A=grid{1};c=zeros(n*n,1);u=zeros(nt,ns);
x=zeros(sz);w=x;
ops={'xSz',sz,'regFun','TV','isNonNegative',1,'xGT',[],'maxSVDofA',1e-4,'verbose',false};
images=zeros([sz 10]); C=zeros(numel(c),10);hist=zeros(10,16);
for k=1:10
    a=NaN;bb=NaN;
    if k>1
        w=solveTwist(b,A,'x0',w,'regWt',1e-15,'tolA',1e-4,'maxIterA',500,ops{:});
        a=norm(A*w(:)-b); bb=norm(A*x(:)-b);
        if abs(bb-a)>1e-12*norm(b)
            cand=abs((T(k)-a)/(bb-a))*l;
            if isfinite(cand)&&cand>0;l=cand;end
        end
    end
    [x,~,obj]=solveTwist(b,A,'x0',x,'regWt',l,'tolA',1e-4,'maxIterA',500,ops{:});
    assert(obj(end)<=obj(1)+1e-9)
    images(:,:,k)=x;
    fine=zeros(nt,ns*q);
    for h=1:q; fine(:,h:q:end)=reshape(grid{h}*x(:),nt,ns);end
    fine=center_axial_boundaries(fine,q);
    [~,dP]=type2_cubic_sampler(u,q);
    slope=dP*fine(:);
    residual=A*x(:)-b;
    s=sum((D*c).^2);mu=scale/(S0+s);
    R=kron(hats(n,scanLevels(k)),hats(n,levels(k)));
    J=spdiags(slope,0,numel(b),numel(b))*B*R;
    g=J'*residual+mu*(R'*(Q*c));
    M=J'*J+mu*(R'*Q*R);
    dc=-(M+1e-12*max(norm(M,1),eps)*speye(size(M,1)))\g;
    dc=dc/max(1,norm(R*dc,inf));
    before=.5*(residual'*residual+mu*s);step=0;after=before;tries=0;
    % Derivatives are approximate. Test the actual ray matrix before
    % accepting a step, and leave the previous fit intact on failure.
    for h=2.^(0:-1:-6)
        trial=c+h*(R*dc);
        if norm(trial,inf)>4;continue;end
        v=reshape(B*trial,nt,ns);
        if min(1+diff(v,1,2),[],'all')<=0;continue;end
        AA=ray(v);tries=tries+1;
        value=.5*(norm(AA*x(:)-b)^2+mu*norm(D*trial)^2);
        if value<=before+1e-4*h*(g'*dc)
            A=AA;u=v;c=trial;step=h;after=value;break
        end
    end
    post=norm(A*x(:)-b);sn=norm(D*c)^2;
    assert(after<=before+1e-10 && abs(after-.5*(post^2+mu*sn))<1e-10)
    assert(post^2+scale*log1p(sn/S0)<=norm(residual)^2+scale*log1p(s/S0)+1e-9)
    C(:,k)=c;
    hist(k,:)=[l mu a bb T(k) numel(obj)-1 norm(residual) post s sn step tries ...
        max(abs(u(:))) min(1+diff(u,1,2),[],'all') before after];
end
[img,~,obj]=solveTwist(b,A,'x0',x,'regWt',l,'tolA',1e-8,'maxIterA',500,ops{:});
assert(obj(end)<=obj(1)+1e-9)
matched=solveTwist(b,A,'x0',zeros(sz),'regWt',weight,'tolA',1e-12,'minIterA',120,'maxIterA',120,ops{:});
f=struct('img',img,'matched',matched,'u',u,'C',C,'history',hist,'images',images,...
    'levels',levels,'scanLevels',scanLevels,'S0',S0);
end
