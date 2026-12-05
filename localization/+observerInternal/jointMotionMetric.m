function [design,info]=jointMotionMetric(seed,cfg,options)
% Minimize the spectral ceiling with seed mode margins and pose support floors.
    z=cfg.invariantObserver;
    theta=z.theta;
    ref=observerInternal.motionDissipation(seed,cfg,options);
    seed.motionRetention=ref.retention;
    seed.motionOptimization=ref.optimization;
    seed.verification.motionDissipation=ref;
    masks=ref.masks;
    floors=min(localizationSupport.poseSourceBounds(cfg),[],2);
    pos=2*floors(1)-seed.inputs.mapCurvatureLoss;
    head=2*floors(3)-seed.inputs.mapCurvatureLoss;
    coupling=localizationSupport.yawCouplingBound(cfg)/theta^2;
    omega=cfg.maximumBodyYawRate/theta;
    speed=[cfg.iss.maximumSpeed/theta;cfg.iss.maximumAcceleration/theta^2];
    P=sdpvar(3,3,'symmetric');
    psi=sdpvar(2,2,'symmetric');
    % Change units of the free heading entries before solving the cones.
    headingScale=sqrt(max(1,abs(seed.P(7:8,7:8))));
    psi=psi.*headingScale;
    ceiling=sdpvar(1);
    constraints=[];
    minimum=seed.verification.minimumEigenvalueP;
    blocks={P,psi};
    indices={1:3,7:8};
    referenceSupport=zeros(2,1);
    for k=1:2
        metric=blocks{k};
        index=indices{k};
        I=eye(numel(index));
        support=seed.P(index,index)\I(:,1);
        referenceSupport(k)=1/support(1);
        constraints=[constraints,metric>=minimum*I,metric>=I(:,1)*I(1,:)/support(1), ...
            ceiling*I>=metric]; %#ok<AGROW>
    end
    % Preserve the uniform gain certificate, including its strictly positive reserve.
    [reference,first,second]=observerInternal.motionPencil(seed.P(1:3,1:3),seed.P(7:8,7:8), ...
        pos,head,coupling,omega,theta,false(1,5),seed.motionBudget);
    regionalMargin=min(min(eig(reference)),min(eig(reference+first+second)));
    bound=(seed.lambda+regionalMargin)/2;
    [base,linear,quad]=observerInternal.motionPencil(P,psi,pos,head,coupling,omega, ...
        theta,false(1,5),seed.motionBudget);
    scale=diag([ones(1,8),repmat(1/sqrt(max(1,-2*seed.P(7,8))),1,2)]);
    uniform=scale*(base-bound*eye(10))*scale;
    constraints=[constraints,uniform>=0];
    if omega>0, constraints=[constraints,uniform+scale*(linear+quad)*scale>=0];end
    n=size(masks,1);
    fractions=cell(n,1);
    budgets=cell(n,1);
    for k=1:n
        mask=masks(k,:);
        mirror=find(all(masks(1:k-1,:)==mask([2,1,4,3,5]),2),1);
        if ~isempty(mirror)
            budgets{k}=budgets{mirror};
            fractions{k}=fractions{mirror};
            continue
        end
        [gram,present,partial]=observerInternal.motionBudgetGram(mask,speed,theta,z.headingRadiusRad);
        budget=diag(gram);
        if any(partial) && any(gram(1,2:3))
            coords=[true;partial];
            select=eye(3); select=select(:,coords);
            budget=select*sdpvar(nnz(coords),1);
            constraints=[constraints,select.'*(diag(budget)-gram)*select>=0]; %#ok<AGROW>
        end
        active=present & (all(partial) | ~partial);
        eta=zeros(2,1);cost=zeros(2,1);
        if any(active)
            select=eye(2);select=select(:,active);
            eta=select*sdpvar(nnz(active),1);
            cost=select*sdpvar(nnz(active),1);
            for i=find(active).'
                constraints=[constraints,eta(i)>=0,[1+cost(i),1;1,1-eta(i)]>=0]; %#ok<AGROW>
            end
        end
        budgets{k}=budget;fractions{k}=eta;
        base=observerInternal.motionPencil(P,psi,pos,head,coupling,omega,theta,mask,budget);
        extra=observerInternal.motionCreditDiagonal(mask,speed,theta,eta,cost);
        mirrorMask=mask([2,1,4,3,5]);
        target=max(ref.margin(k),ref.margin(all(masks==mirrorMask,2)));
        F=scale*(base+diag(extra)-target*eye(10))*scale;
        if all(partial) && omega>0
            interval=observerInternal.motionIntervalConstraints(F,scale*linear*scale,scale*quad*scale);
        elseif omega>0
            interval=[F>=0,F+scale*(linear+quad)*scale>=0];
        else
            interval=(F>=0);
        end
        constraints=[constraints,interval]; %#ok<AGROW>
    end
    result=optimize(constraints,ceiling/sqrt(max(1,max(eig(seed.P)))),options);
    design=seed;
    info=struct('solverCode',result.problem,'solverInfo',string(result.info),'accepted',false, ...
        'referenceSpectralCeiling',seed.verification.maximumEigenvalueP,'referenceModeMargins',ref.margin, ...
        'referenceMetricFloor',minimum,'referencePoseEnergyPerRadiusSquared',referenceSupport, ...
        'uniformMarginFloor',bound,'objective',value(ceiling));
    info.selection="solver did not return a usable candidate";
    if ~ismember(result.problem,[0,4]),return;end
    info.selection="candidate failed numerical feasibility checks";
    candidate=seed;
    candidate.P=blkdiag(value(P),value(P),value(psi));
    candidate.motionMaskBudgets=zeros(n,3);
    for k=1:n
        budget=value(budgets{k});
        mask=masks(k,:);
        gram=observerInternal.motionBudgetGram(mask,speed,theta,z.headingRadiusRad);
        if any(~isfinite(budget)),return;end
        budget=budget+max(0,-min(eig(diag(budget)-gram)));
        candidate.motionMaskBudgets(k,:)=budget.';
        candidate.motionRetention(k,:)=max(0,value(fractions{k})).';
    end
    if any(~isfinite(candidate.P),'all') || any(~isfinite(candidate.motionRetention) | candidate.motionRetention>=1,'all')
        return
    end
    [~,flag]=chol(candidate.P);
    if flag~=0,return;end
    [F,first,second]=observerInternal.motionPencil(candidate.P(1:3,1:3),candidate.P(7:8,7:8), ...
        pos,head,coupling,omega,theta,false(1,5),seed.motionBudget);
    tol=1e-7;
    if min(min(eig(F)),min(eig(F+first+second))) < bound-tol*max(1,abs(bound)),return;end
    % Break ties in the ceiling objective by maximizing each mode margin
    % at the common metric. Keep the jointly feasible witness if it is better.
    joint=observerInternal.motionDissipation(candidate,cfg);
    refined=observerInternal.motionDissipation(candidate,cfg,options);
    better=refined.margin>joint.margin;
    candidate.motionRetention(better,:)=refined.retention(better,:);
    candidate.motionOptimization=refined.optimization;
    checked=localizationSupport.verifyInvariantDesign(candidate,cfg);
    if ~checked.certified,return;end
    % Enforce the stated performance floors to numerical precision.
    info.selection="candidate did not improve the ceiling subject to the reference floors";
    if checked.maximumEigenvalueP>=info.referenceSpectralCeiling || ...
            checked.minimumEigenvalueP<minimum-tol*minimum || ...
            any(checked.motionDissipation.margin<ref.margin-tol*max(1,abs(ref.margin)))
        return
    end
    for k=1:2
        i=indices{k};
        e=zeros(numel(i),1);
        e(1)=1;
        if (e.'*(candidate.P(i,i)\e))*referenceSupport(k)>1+tol,return;end
    end
    candidate.verification=checked;
    design=candidate;
    info.accepted=true;
    info.selection="verified joint metric";
end
