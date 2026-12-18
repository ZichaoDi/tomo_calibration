function run_manuscript(ids)
% Main 90-view manuscript comparison, with fixed mu and adaptive TV.
% The geometry, target schedule, inner budgets and final solve are those
% of the comp_half branch of the original Type II comparison script.
if nargin==0; ids=[334 434 344 444]; end
here=fileparts(mfilename('fullpath'));
src=fullfile(fileparts(here),'XH201202');
priorPath=path;
restore=onCleanup(@()path(priorPath));
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'),src,'-begin');
assert(strcmp(which('XTM_Tensor_XH'),fullfile(fileparts(here),'XH201202','XTM_Tensor_XH.m')))
dest=fullfile(here,'single_image_smooth256','manuscript');
if ~isfolder(dest); mkdir(dest); end
sz=[256 256]; nt=90; ns=374; q=4;
for id=ids(:)'
    assert(ismember(id,[334 434 344 444]))
    name=sprintf('case_%d.mat',id);
    data=load(fullfile(here,'fixtures','manuscript',name));
    assert(isequal(size(data.measured),[nt ns]) && data.maxDrift==4)
    if ~exist('grid','var')
        scale=data.normalizer;
        grid=make_type2_differentiable_grid(sz,nt,ns,scale,q);
        rows=reshape(1:nt*ns*q,nt,[]);
        nominal=grid(reshape(rows(:,1:q:end),[],1),:);
    end
    assert(scale==data.normalizer)
    [nominalImage,nominalLambda]=reconstruct(data,sz,nominal,[],q);
    [cubicImage,cubicLambda,drift]=reconstruct(data,sz,nominal,grid,q);
    save(fullfile(dest,name),'nominalImage','nominalLambda','cubicImage','cubicLambda','drift','-v7')
    fprintf('Case %d  nominal %.4f dB   cubic %.4f dB\n',id,...
        scan_psnr(nominalImage,data.truth),scan_psnr(cubicImage,data.truth))
end
end

function [x,weights,u]=reconstruct(data,sz,A,grid,q)
y=data.measured; [nt,ns]=size(y); b=y(:);
u=zeros(nt,ns); x=zeros(sz); w=x; weights=zeros(10,1);
l=data.lambda0; eta=data.noiseNorm;
g=exp(-0.5*(-3:3).^2);
z=conv2(y,g/sum(g),'same');
delta=z(:,3:end)-z(:,1:end-2);
allowance=zeros(10,1);
allowance(2:6)=norm(delta(:))*(5:-1:1)'/5/2;
target=hypot(eta,allowance);
opts={'xSz',sz,'regFun','TV','isNonNegative',1,'maxIterA',500,...
      'xGT',[],'maxSVDofA',1e-4,'verbose',false};
for k=1:10
    if k>1
        w=solveTwist(b,A,'x0',w,'regWt',1e-15,'tolA',1e-4,opts{:});
        alpha=norm(b-A*w(:)); beta=norm(b-A*x(:));
        if abs(beta-alpha)>1e-12*norm(b)
            candidate=abs((target(k)-alpha)/(beta-alpha))*l;
            if isfinite(candidate) && candidate>0; l=candidate; end
        end
    end
    weights(k)=l;
    x=solveTwist(b,A,'x0',x,'regWt',l,'tolA',1e-4,opts{:});
    if ~isempty(grid)
        fine=reshape(grid*x(:),nt,ns*q);
        fine=center_axial_boundaries(fine,q);
        pred=reshape(A*x(:),nt,ns);
        [u,~,info]=fit_type2_cubic_h1(y,fine,q,data.maxDrift,u,pred,eta,3e-4,250,1);
        assert(abs(norm(type2_cubic_sampler(u,q)*fine(:)-b)-info.chosenResidual)<1e-9)
        A=XTM_Tensor_XH(sz,nt,ns,u)/data.normalizer;
    end
    fprintf('Cubic %d, round %d, lambda %.8g\n',~isempty(grid),k,l)
end
% Freeze the final positions and solve once more using the measured data.
x=solveTwist(b,A,'x0',x,'regWt',l,'tolA',1e-8,opts{:});
end
