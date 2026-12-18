function run_row85(inputFile,folds)
% Reproduce the paper's guarded Paunesku comparison from the processed MAT file.
% Fold 0 is a separate all-data reconstruction with no validation score.
if nargin<2; folds=0:3; end
assert(isfile(inputFile) && all(ismember(folds,0:3)))
here=fileparts(mfilename('fullpath'));
src=fullfile(fileparts(here),'XH201202');
previous=path; restore=onCleanup(@()path(previous));
addpath(fullfile(src,'lib'),fullfile(src,'lib','TwIST_v2'),src,'-begin');
proj=fullfile(here,'measured_angles');
addpath(proj,'-begin');
assert(strcmp(which('XTM_Tensor_XH'),fullfile(proj,'XTM_Tensor_XH.m')))
data=load(inputFile);
root=fullfile(here,'single_image_smooth256','row85');
for fold=folds(:)'
    run_fold(data,fold,'main',root)
    if fold>0; run_fold(data,fold,'endpoint',root); end
end
end

function run_fold(data,fold,mode,root)
isSecant=strcmp(mode,'endpoint');
outDir=fullfile(root,['cubic_' mode]);
if ~exist(outDir,'dir'); mkdir(outDir); end
output=fullfile(outDir,sprintf('fold%d.mat',fold));
channels={'P','S','Ca','Ti','Fe','Zn'};
S=double(data.Ca_global);
angles=double(data.angles_deg(:));
[nt,ns]=size(S); sz=[82,82];
assert(nt==48 && ns==82 && numel(angles)==nt);
assert(all(abs(angles/90-round(angles/90))>1e-9)); % no exact axial views
normalizer=max(full(sum(XTM_Tensor_XH(sz,nt,ns,[],[],[],[],angles),2)));
assert(normalizer>0);
B=.6; mu=3e-4; q=4; imageIterations=500; driftIterations=250;

[train,test]=guarded_masks(nt,ns,fold);
M=spdiags(double(train(:)),0,numel(S),numel(S));
b=S; b(~train)=0;
ray=@(shift) XTM_Tensor_XH(sz,nt,ns,shift,[],[],[],angles)/normalizer;
[p,Wstart]=fitPerView(b,train,b(:),M,angles,sz,normalizer,5,10);
A=M*ray(repmat(p,1,ns));
opts=imageOptions(sz,1e-15,1000,5,1e-10);
Wz=solveTwist(b(:),A,'x0',Wstart,opts{:});
floorEstimate=norm(A*Wz(:)-b(:));
target=floorEstimate+0.012*norm(b(:));
lambda0=0.001*(1+target/(sqrt(nnz(train))*max(b(:))))*(1+B);
assert(abs(target-floorEstimate-0.012*norm(b(:)))<1e-10);
pField=repmat(p,1,ns);
% No padding across unobserved measurements in the geometry allowance.
% Masked normalized convolution ignores held-out and guard values, while
% retaining the original zero extension at the external scan boundaries.
g=exp(-.5*(-3:3).^2); g=g/sum(g);
denom=1-conv2(double(~train),g,'same');
z=conv2(b,g,'same')./max(denom,eps);
ok=train(:,1:end-2)&train(:,2:end-1)&train(:,3:end);
diffs=z(:,3:end)-z(:,1:end-2);
G=norm(diffs(ok));
K=10; c=.5;
T=target*ones(1,K);
T(2:6)=hypot(target,c*G*(5:-1:1)/5);
fprintf('START %s fold %d, floor %.6f, T %.6f, G %.6f, lambda0 %.7f\n',mode,fold,floorEstimate,target,G,lambda0);
% The per-view shift is constant along a scan. One fine projection per
% view suffices, sampled relative to that view's fitted zero position.
Lgrid=cell(1,q);
if isSecant
    Lgrid{1}=ray(pField);
    Lminus=ray(pField-B); Lplus=ray(pField+B);
else
    for j=1:q; Lgrid{j}=ray(pField+(j-1)/q); end
end
Lp=Lgrid{1};
options=@(l) imageOptions(sz,l,imageIterations,imageIterations,1e-12);
if isSecant
    D0=load(fullfile(root,'cubic_main',sprintf('fold%d.mat',fold)));
    assert(isequal(train,D0.train) && isequal(test,D0.test) && isequal(D0.p,p));
    assert(isequal(T,D0.T) && isequal(Wstart,D0.Wstart) && K==D0.K);
    ref=D0.ref;
else
    ref=fit(false);
end
cal=fit(true);
arms={ref,cal};
% A third geometry control uses the calibrated arm's final image weight.
names={'per_view','cubic','per_view_cubic_lambda'};
if strcmp(mode,'endpoint'); names={'per_view','endpoint','per_view_endpoint_lambda'}; end
lambda=[ref.lambda,cal.lambda,cal.lambda];
images=zeros([sz,6,3]); predictions=zeros(nt,ns,6,3);
trainResidual=zeros(6,3); testResidual=nan(6,3);
for a=1:3
    L=Lp; if a==2; L=ray(pField+cal.u); end
    A=M*L; opts=options(lambda(a));
    for j=1:6
        y=double(data.([channels{j} '_global']));
        if j==3 && a<=2
            x=arms{a}.image;
        else
            x0=images(:,:,j,1);
            x=solveTwist(M*y(:),A,'x0',x0,opts{:});
        end
        images(:,:,j,a)=x;
        pred=reshape(L*x(:),nt,ns); predictions(:,:,j,a)=pred;
        trainResidual(j,a)=norm(pred(train)-y(train))/norm(y(train));
        if any(test(:)); testResidual(j,a)=norm(pred(test)-y(test))/norm(y(test)); end
    end
end
assert(all(isfinite(images(:))) && min(images(:))>=-1e-8);
fprintf('RESULT %s fold %d, Ca per-view %.6f fit %.6f matched %.6f, reversals %d\n',mode,fold,testResidual(3,:),cal.history(end,8));
disp(testResidual)
save(output,'fold','mode','channels','names','angles','train','test','p','Wstart','T','G','c','target','floorEstimate','normalizer','lambda0','lambda','K','mu','B','q','imageIterations','driftIterations','ref','cal','images','predictions','trainResidual','testResidual','-v7');

    function arm=fit(doFit)
        xprev=Wstart; wz=zeros(sz);
        u=zeros(nt,ns); l=lambda0;
        Lcurrent=Lp;
        hist=nan(K,10); offsets=zeros(nt,ns,K);
        for k=1:K
            Ac=M*Lcurrent;
            alpha=NaN; beta=NaN;
            if k>1
                opts0=imageOptions(sz,1e-15,500,5,1e-4);
                xold=xprev;
                wz=solveTwist(b(:),Ac,'x0',wz,opts0{:});
                alpha=norm(Ac*wz(:)-b(:));
                beta=norm(Ac*xold(:)-b(:));
                if abs(beta-alpha)>1e-12*norm(b(:))
                    candidate=l*abs((T(k)-alpha)/(beta-alpha));
                    if isfinite(candidate) && candidate>0; l=candidate; end
                end
            end
            opt=options(l);
            xstep=solveTwist(b(:),Ac,'x0',xprev,opt{:});
            projected=reshape(Lcurrent*xstep(:),nt,ns);
            if doFit && isSecant
                minus=reshape(Lminus*xstep(:),nt,ns).*train;
                plus=reshape(Lplus*xstep(:),nt,ns).*train;
                u=fit_type2_endpoint_h1(b,minus,plus,B,mu,[],driftIterations,true);
                Lcurrent=ray(pField+u);
            elseif doFit
                fine=zeros(nt,q*ns);
                for jj=1:q
                    fine(:,jj:q:end)=reshape(Lgrid{jj}*xstep(:),nt,ns);
                end
                [u,usedMu,info]=fit_type2_cubic_h1(b,fine,q,B,u,projected,T(k),mu,driftIterations,1,train);
                assert(usedMu==mu);
                assert(max(diff(info.objectiveHistory))<1e-8);
                Lcurrent=ray(pField+u);
            end
            step=1+diff(u,1,2);
            offsets(:,:,k)=u;
            hist(k,:)=[l,T(k),alpha,beta,norm(projected(train)-b(train)),...
                norm(M*(Lcurrent*xstep(:))-b(:)),sqrt(mean(u(:).^2)),...
                nnz(step<=0),min(step(:)),mean(abs(u(:))>=.95*B)];
            fprintf('%s %d fit=%d round=%d lambda=%.7g, min step=%.4f, reversed=%d\n',mode,fold,doFit,k,l,min(step(:)),nnz(step<=0));
            xprev=xstep;
        end
        img=solveTwist(b(:),M*Lcurrent,'x0',xprev,opt{:});
        arm=struct('u',u,'image',img,'lambda',l,'history',hist,'offsets',offsets);
    end
end

function options = imageOptions(objectSize,lambda,maxIter,minIter,tol)
options = {'xSz',objectSize,'regFun','TV','regWt',lambda, ...
    'isNonNegative',1,'maxIterA',maxIter,'minIterA',minIter, ...
    'xGT',[],'maxSVDofA',1e-4,'tolA',tol,'verbose',false};
end

function [p,Wprevious,history] = fitPerView(S,train,b,M,angles, ...
        objectSize,normalizer,pLimit,pRounds)
[nTheta,nTau] = size(S);
p = zeros(nTheta,1);
Wprevious = zeros(objectSize);
derivativeStep = 0.1;
maxPerViewStep = 0.75;
history = nan(pRounds,3);
options = imageOptions(objectSize,0.001,250,5,1e-5);
for k = 1:pRounds
    pField = repmat(p,1,nTau);
    L = XTM_Tensor_XH(objectSize,nTheta,nTau,pField,[],[],[],angles)/normalizer;
    W = solveTwist(b,M*L,'x0',Wprevious,options{:});
    prediction = reshape(L*W(:),nTheta,nTau);
    Lplus = XTM_Tensor_XH(objectSize,nTheta,nTau,pField+derivativeStep, ...
                          [],[],[],angles)/normalizer;
    Lminus = XTM_Tensor_XH(objectSize,nTheta,nTau,pField-derivativeStep, ...
                           [],[],[],angles)/normalizer;
    slope = reshape((Lplus-Lminus)*W(:)/(2*derivativeStep),nTheta,nTau);
    weighted = double(train);
    step = sum(weighted.*slope.*(S-prediction),2) ./ ...
           max(sum(weighted.*slope.^2,2),1e-10);
    step = max(-maxPerViewStep,min(maxPerViewStep,step));
    candidate = max(-pLimit,min(pLimit,p+step));
    Lcandidate = XTM_Tensor_XH(objectSize,nTheta,nTau, ...
        repmat(candidate,1,nTau),[],[],[],angles)/normalizer;
    candidatePrediction = reshape(Lcandidate*W(:),nTheta,nTau);
    accept = sum(weighted.*(S-candidatePrediction).^2,2) < ...
             sum(weighted.*(S-prediction).^2,2);
    pNext = p;
    pNext(accept) = candidate(accept);
    history(k,:) = [norm((prediction-S).*weighted,'fro')/norm(b), ...
                    sqrt(mean(pNext.^2)),max(abs(pNext-p))];
    fprintf('Per-view round %d: train residual %.5f, p RMS %.3f, max step %.3f.\n', ...
            k,history(k,1),history(k,2),history(k,3));
    Wprevious = W;
    p = pNext;
    if history(k,3)<0.005
        history = history(1:k,:);
        break;
    end
end
Lp = XTM_Tensor_XH(objectSize,nTheta,nTau, ...
    repmat(p,1,nTau),[],[],[],angles)/normalizer;
Wprevious = solveTwist(b,M*Lp,'x0',Wprevious,options{:});
end

function [train,test]=guarded_masks(nt,ns,fold)
% Recreate the original continuous RNG stream across the three folds.
train=true(nt,ns); test=false(nt,ns);
if fold==0; return; end
stream=RandStream('mt19937ar','Seed',31885);
for pass=1:fold
    for view=1:nt
        starts=[randi(stream,[15,30]),randi(stream,[49,64])];
        if pass~=fold; continue; end
        for first=starts
            test(view,first:first+2)=true;
            train(view,first-3:first+5)=false;
        end
    end
end
assert(all(sum(train,2)==64) && all(sum(test,2)==6) && ~any(train(:)&test(:)))
end
