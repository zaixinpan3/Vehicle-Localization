function certificate=motionDissipation(design,cfg,options)
% At the deployed metric, maximize a fixed-gain decay margin for each mask.
% With no solver options, verify the stored fractions directly from the model.
    solve=nargin==3;
    z=cfg.invariantObserver;
    masks=logical(dec2bin(0:31,5)-'0');
    single=[xor(masks(:,1),masks(:,2)),xor(masks(:,3),masks(:,4))];
    if ~design.inputs.allowPartialPlanarBlocks
        masks=masks(~any(single,2),:);
    end
    n=size(masks,1);
    if solve
        eta=zeros(n,2);
        solverCode=nan(n,1);
        solverObjective=nan(n,1);
    else
        eta=design.motionRetention;
        validateattributes(eta,{'double'},{'real','finite','size',[n,2],'>=',0,'<',1});
    end
    floor=min(localizationSupport.poseSourceBounds(cfg),[],2);
    speed=[cfg.iss.maximumSpeed/z.theta;cfg.iss.maximumAcceleration/z.theta^2];
    omega=cfg.maximumBodyYawRate/z.theta;
    coupling=localizationSupport.yawCouplingBound(cfg)/z.theta^2;
    P=design.P(1:3,1:3);
    U=coupling*kron(eye(2),P(:,3));
    drift0=observerInternal.translationDriftForm(P,0,0);
    linear=blkdiag(drift0-observerInternal.translationDriftForm(P,omega,0),zeros(4));
    quadratic=blkdiag(drift0-observerInternal.translationDriftForm(P,0,omega^2),zeros(4));
    margin=zeros(n,1);zeroMargin=margin;
    for k=1:n
        mask=masks(k,:);
        present=[any(mask(1:2));any(mask(3:4))];
        partial=[xor(mask(1),mask(2));xor(mask(3),mask(4))];
        budget=design.motionBudget;
        if ~any(partial)
            budget=[z.headingRadiusRad^2*sum(speed(present).^2)/(8*z.theta);0;0];
        else
            budget(2:3)=budget(2:3).*partial;
        end
        % The off-diagonals of the remainder Gram are nonnegative. Removing
        % rows or derivative coordinates preserves a diagonal majorant.
        position=2*floor(1)-design.inputs.mapCurvatureLoss;
        heading=2*floor(3)-design.inputs.mapCurvatureLoss-budget(1);
        psi=design.P(7:8,7:8);
        yaw=-2*psi(1,2)+2*mask(5)/z.theta;
        Q=diag(repmat([position;-budget(2:3)],2,1))-drift0;
        base=[Q,zeros(6,2),U;zeros(2,6),heading*eye(2),psi(1,1)*eye(2); ...
            U.',psi(1,1)*eye(2),yaw*eye(2)];
        verify=@(fraction) verifiedMargin(base,linear,quadratic,P(:,3), ...
            mask,partial,speed,z.theta,fraction);
        zeroMargin(k)=verify([0;0]);
        if solve && any(present)
            mirror=find(all(masks(1:k-1,:)==mask([2,1,4,3,5]),2),1);
            if ~isempty(mirror)
                eta(k,:)=eta(mirror,:);
                solverCode(k)=solverCode(mirror);
                solverObjective(k)=solverObjective(mirror);
            else
                active=present;
                if nnz(partial)==1
                    % A single rank-one credit leaves the lowest double
                    % eigenvalue unchanged and spends heading reserve.
                    active=present & ~partial;
                end
                if any(active)
                    [eta(k,:),solverCode(k),solverObjective(k)]=optimizeFractions( ...
                        base,linear,quadratic,mask,active,speed,z.theta,options,verify, ...
                        zeroMargin(k),all(partial));
                end
            end
        end
        assert(all(eta(k,~present)==0),'Inactive blocks cannot supply dissipation.');
        margin(k)=verify(eta(k,:).');
    end
    certificate=struct('masks',masks,'retention',eta,'margin',margin, ...
        'zeroPlanarCreditMargin',zeroMargin,'commonMargin',min(margin));
    if solve
        % NaN indicates a mask handled analytically. Solver objectives are
        % numerical estimates. The independent check supplies each margin.
        certificate.optimization=struct('masks',masks,'solverCode',solverCode, ...
            'solverObjective',solverObjective);
    end
end

function [selected,solverCode,objective]=optimizeFractions(base,linear,quadratic,mask,active,speed, ...
        theta,options,verify,best,doublePartial)
    selected=zeros(1,2);
    fraction=sdpvar(2,1);cost=sdpvar(2,1);lambda=sdpvar(1);
    constraints=[fraction>=0,cost>=0];
    for i=1:2
        if active(i)
            constraints=[constraints,[1+cost(i),1;1,1-fraction(i)]>=0]; %#ok<AGROW>
        else
            constraints=[constraints,fraction(i)==0,cost(i)==0]; %#ok<AGROW>
        end
    end
    shifted=base+diag(allocation(mask,speed,theta,fraction,cost))-lambda*eye(10);
    if ~any(linear(:)) && ~any(quadratic(:))
        interval=(shifted>=0);
    elseif doublePartial
        % Equilibrate the lifted matrices before introducing the Gram variables.
        scale=diag(1./sqrt(max(1,abs(diag(base)))));
        interval=observerInternal.motionIntervalConstraints(scale*shifted*scale, ...
            scale*linear*scale,scale*quadratic*scale);
    else
        interval=[shifted>=0,shifted+linear+quadratic>=0];
    end
    result=optimize([constraints,interval],-lambda,options);
    solverCode=result.problem;
    objective=value(lambda);
    candidate=max(0,value(fraction)).*active;
    if ismember(solverCode,[0,4]) && all(isfinite(candidate) & candidate<1) && verify(candidate)>best
        selected=candidate.';
    end
end

function extra=allocation(mask,speed,theta,eta,cost)
    credit=[0;eta(1)*mask(1);eta(2)*mask(3);0;eta(1)*mask(2);eta(2)*mask(4)];
    extra=(2/theta)*[credit;-sum(speed.^2.*cost)*ones(2,1);zeros(2,1)];
end

function [bound,x]=verifiedMargin(base,linear,quadratic,p3,mask,partial,speed,theta,fraction)
    extra=allocation(mask,speed,theta,fraction,fraction./(1-fraction));
    [bound,x]=observerInternal.motionRateMargin(base+diag(extra),linear,quadratic, ...
        p3,nnz(partial & fraction>0));
end
