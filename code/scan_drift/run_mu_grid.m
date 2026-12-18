function run_mu_grid(ids)
% Paired calibration study. Simulate once, fit each method to the same y.
here=fileparts(mfilename('fullpath')); root=fullfile(here,'single_image_smooth256','adaptive_grid');
src=fullfile(here,'..','XH201202');
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'));
addpath(here,'-begin'); addpath(fullfile(here,'siddon_projector'),'-begin');
jobs=readtable(fullfile(root,'design.csv')); D=load(fullfile(root,'inputs.mat'));
if nargin==0; ids=jobs.id'; end
sz=[64 64]; ns=100; q=4; G=6;
ops={'xSz',sz,'regFun','TV','isNonNegative',1,'xGT',[],'maxSVDofA',1e-4,'verbose',false};
nt=0; grid=cell(1,q);
for id=ids(:)'
    dst=fullfile(root,sprintf('pair_%03d.mat',id)); if isfile(dst); continue; end
    j=jobs(id,:); assert(j.id==id)
    timer=tic;
    if j.views~=nt
        nt=j.views;
        ray=@(u)XTM_Tensor_XH(sz,nt,ns,u)/D.normalizer;
        for l=1:q; grid{l}=ray((l-1)/q); end
    end
    raw=D.drift(1:96/nt:end,:,j.field-4)*j.bound/4;
    if strcmp(j.kind{1},'within'); raw=raw-mean(raw,2); end
    assert(max(abs(raw(:)))<=j.bound && min(1+diff(raw,1,2),[],'all')>0)
    if j.order==1; groups=reshape(1:nt,[],G); acq='moving';
    else; groups=reshape(1:nt,G,[])'; acq='interlaced'; end
    truth=D.objects(:,:,j.object); drift=zeros(nt,ns); drift(groups(:),:)=raw;
    clean=reshape(ray(drift)*truth(:),nt,ns);
    seed=810000+100*j.object+j.field; rng(seed,'twister');
    z=randn(96,ns); z=z(1:96/nt:end,:);
    peak=max(clean(:)); y=min(peak,max(0,clean+z*(j.noise*.01*peak)));
    eta=norm(y-clean,'fro');
    g=exp(-.5*(-3:3).^2); z=conv2(y,g/sum(g),'same');
    T=eta*ones(10,1); T(2:6)=hypot(eta,.5*norm(z(:,3:end)-z(:,1:end-2),'fro')*(5:-1:1)'/5);
    scan=struct('nominal',grid{1},'y',y,'eta',eta,'T',T,'seed',seed,'G',G,...
        'groups',groups,'objectSize',sz,'lambda0',1e-5*nt/90);
    base=direct(scan,grid,ray,ops,false); scan.matchedLambda=base.lambda(end);
    matchedLambda=scan.matchedLambda;
    t0=toc(timer);
    cubic=direct(scan,grid,ray,ops,true);
    t1=toc(timer);
    warp=run_variational_alignment(scan);
    t2=toc(timer);
    assert(norm(base.images(:,:,1)-warp.images(:,:,1),'fro')<1e-5)
    assert(isequal(base.images(:,:,1),cubic.images(:,:,1)))
    % Only evaluate truth after fitting and both final solves.
    nominal=reshape(grid{1}*truth(:),nt,ns);
    base=score(base,truth,clean,nominal,y); cubic=score(cubic,truth,clean,nominal,y);
    warp=score(warp,truth,clean,nominal,y);
    seconds=[t0 t1-t0 t2-t1]; settings=table2struct(j);
    partial=[dst '.part.mat'];
    save(partial,'id','acq','settings','truth','drift','clean','y','eta','T','matchedLambda','groups',...
        'peak','seed','base','cubic','warp','seconds','-v7');
    movefile(partial,dst)
    fprintf('pair %03d v%d b%d n%d %s %.1fs [%.1f %.1f %.1f] matched %.2f %.2f %.2f\n',...
       id,nt,j.bound,j.noise,acq,toc(timer),seconds,base.cold(1),cubic.cold(1),warp.cold(1))
end
end

function fit=direct(scan,grid,ray,ops,calibrate)
y=scan.y; b=y(:); [nt,ns]=size(y); order=scan.groups(:); yt=y(order,:);
A=grid{1}; x=zeros(scan.objectSize); w=x; u=zeros(nt,ns); mu=3e-4;
l=scan.lambda0; T=scan.T; q=numel(grid);
images=zeros([size(x),10]); L=zeros(10,1); M=L; history=zeros(10,6);
if calibrate; U=zeros(nt,ns,10); records=cell(10,1); end
for k=1:10
    alpha=NaN; beta=NaN;
    if k>1
        w=solveTwist(b,A,'x0',w,'regWt',1e-15,'tolA',1e-4,'maxIterA',500,ops{:});
        alpha=norm(A*w(:)-b); beta=norm(A*x(:)-b);
        if abs(beta-alpha)>1e-12*norm(b)
            cand=abs((T(k)-alpha)/(beta-alpha))*l;
            if isfinite(cand) && cand>0; l=cand; end
        end
    end
    [x,~,obj]=solveTwist(b,A,'x0',x,'regWt',l,'tolA',1e-4,'maxIterA',500,ops{:});
    assert(obj(end)<=obj(1)+1e-9)
    images(:,:,k)=x; L(k)=l;
    pred=reshape(A*x(:),nt,ns);
    if calibrate
        fine=zeros(nt,q*ns);
        for h=1:q; fine(:,h:q:end)=reshape(grid{h}*x(:),nt,ns); end
        fine=center_axial_boundaries(fine,q);
        [v,mu,rec]=select_cubic_score(yt,fine(order,:),q,4,u(order,:),pred(order,:),scan.eta,mu,[3e-5 .03],250);
        u(order,:)=v; M(k)=mu; records{k}=rec;
        assert(abs(norm(type2_cubic_sampler(u,q)*fine(:)-b)-rec.rho)<1e-8)
        A=ray(u); U(:,:,k)=u;
    end
    history(k,:)=[alpha beta T(k) numel(obj)-1 norm(pred-y,'fro') norm(A*x(:)-b)];
end
[img,~,obj]=solveTwist(b,A,'x0',x,'regWt',l,'tolA',1e-8,'maxIterA',500,ops{:});
finalIter=numel(obj)-1;
if calibrate; lm=scan.matchedLambda; else; lm=l; end
[matched,~,obj]=solveTwist(b,A,'x0',zeros(size(x)),'regWt',lm,'tolA',1e-12,...
    'minIterA',120,'maxIterA',120,ops{:});
assert(numel(obj)==121)
fit=struct('img',img,'matched',matched,'lambda',L,'images',images,'finalIter',finalIter,'history',history);
fit.forward=@(v) reshape(A*v(:),nt,ns);
if calibrate; fit.u=u; fit.U=U; fit.mu=M; fit.records=records; end
end

function fit=score(fit,truth,clean,nominal,y)
F=fit.forward;
sc=@(v)[scan_psnr(v,truth) ssim(v,truth) norm(F(v)-y,'fro')/norm(y,'fro')];
fit.warm=sc(fit.img); fit.cold=sc(fit.matched);
fit.transfer=F(truth); den=norm(nominal-clean,'fro');
if den<1e-12; fit.explained=NaN; else; fit.explained=1-(norm(fit.transfer-clean,'fro')/den)^2; end
fit=rmfield(fit,'forward');
end
