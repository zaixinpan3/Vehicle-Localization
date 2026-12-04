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
    else
        eta=design.motionRetention;
        validateattributes(eta,{'double'},{'real','finite','size',[n,2],'>=',0,'<',1});
    end
    floor=min(localizationSupport.poseSourceBounds(cfg),[],2);
    speed=[cfg.iss.maximumSpeed/z.theta;cfg.iss.maximumAcceleration/z.theta^2];
    omega=cfg.maximumBodyYawRate/z.theta;
    coupling=2*(cfg.iss.maximumAcceleration+cfg.maximumBodyYawRate*cfg.iss.maximumSpeed)/z.theta^2;
    P=design.P(1:3,1:3);
    U=coupling*kron(eye(2),P(:,3));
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
        blocks=cell(1,3);
        coordinates=[0,0;omega,omega^2;omega/2,0];
        for j=1:3
            drift=observerInternal.translationDriftForm(P,coordinates(j,1),coordinates(j,2));
            Q=diag(repmat([position;-budget(2:3)],2,1))-drift;
            blocks{j}=[Q,zeros(6,2),U;zeros(2,6),heading*eye(2),psi(1,1)*eye(2); ...
                U.',psi(1,1)*eye(2),yaw*eye(2)];
        end
        zeroMargin(k)=verifiedMargin(blocks,mask,speed,z.theta,[0;0]);
        if solve && any(present)
            mirror=find(all(masks(1:k-1,:)==mask([2,1,4,3,5]),2),1);
            if ~isempty(mirror)
                eta(k,:)=eta(mirror,:);
            else
                eta(k,:)=optimizeFractions(blocks,mask,present,partial,speed,z.theta,options,zeroMargin(k));
            end
        end
        assert(all(eta(k,~present)==0),'Inactive blocks cannot supply dissipation.');
        margin(k)=verifiedMargin(blocks,mask,speed,z.theta,eta(k,:).');
    end
    certificate=struct('masks',masks,'retention',eta,'margin',margin, ...
        'zeroPlanarCreditMargin',zeroMargin,'commonMargin',min(margin));
end

function selected=optimizeFractions(blocks,mask,present,partial,speed,theta,options,best)
    selected=zeros(1,2);
    % Exact endpoints for isotropic credit. A triangle also
    % admits directional credit when a planar row is missing.
    choices=unique([present & ~partial,present].','rows');
    for active=choices.'
        if ~any(active),continue;end
        fraction=sdpvar(2,1);cost=sdpvar(2,1);lambda=sdpvar(1);
        constraints=[fraction>=0,cost>=0];
        for i=1:2
            if active(i)
                constraints=[constraints,[1+cost(i),1;1,1-fraction(i)]>=0]; %#ok<AGROW>
            else
                constraints=[constraints,fraction(i)==0,cost(i)==0]; %#ok<AGROW>
            end
        end
        extra=allocation(mask,speed,theta,fraction,cost);
        for j=1:(2+any(partial & active))
            constraints=[constraints,blocks{j}+diag(extra)>=lambda*eye(10)]; %#ok<AGROW>
        end
        result=optimize(constraints,-lambda,options);
        candidate=max(0,value(fraction)).*active;
        if ~ismember(result.problem,[0,4]) || any(~isfinite(candidate) | candidate>=1),continue;end
        bound=verifiedMargin(blocks,mask,speed,theta,candidate);
        if bound>best
            best=bound;selected=candidate.';
        end
    end
end

function extra=allocation(mask,speed,theta,eta,cost)
    credit=[0;eta(1)*mask(1);eta(2)*mask(3);0;eta(1)*mask(2);eta(2)*mask(4)];
    extra=(2/theta)*[credit;-sum(speed.^2.*cost)*ones(2,1);zeros(2,1)];
end

function bound=verifiedMargin(blocks,mask,speed,theta,fraction)
    partial=[xor(mask(1),mask(2));xor(mask(3),mask(4))];
    extra=allocation(mask,speed,theta,fraction,fraction./(1-fraction));
    bound=Inf;
    for j=1:(2+any(partial & fraction>0))
        M=blocks{j}+diag(extra);
        bound=min(bound,min(eig((M+M.')/2))-64*eps(max(1,norm(M,'fro'))));
    end
end
