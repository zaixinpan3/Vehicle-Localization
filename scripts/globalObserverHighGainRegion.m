function region=globalObserverHighGainRegion(cfg)
% Uniform base-gain boundary with motion remainder budgets.
% Fixed-gain dissipation margins are evaluated by synthesizeMncavInvariantDesign.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
    end
    setupVehicleLocalization();
    inputs=localizationSupport.invariantInputs(cfg);
    floors=min(localizationSupport.poseSourceBounds(cfg),[],2);
    position=2*floors(1)-inputs.lambda-inputs.mapCurvatureLoss;
    heading=2*floors(3)-inputs.lambda-inputs.mapCurvatureLoss;
    rate=inputs.bodyYawRateBound;
    region=struct('thetaInfimum',Inf,'maxScaledYawRate',0);
    if position<=0 || heading<=0,return;end
    radius=inputs.headingRadiusRad;
    speed=inputs.iss.maximumSpeed/2;
    acceleration=inputs.iss.maximumAcceleration/2;
    speedScale=((radius*speed)^2/(2*heading))^(1/3);
    accelScale=((radius*acceleration)^2/(2*heading))^(1/5);
    if rate==0
        % At zero rate the chain permits arbitrary finite derivative losses.
        % Only the infimum heading loss can constrain the boundary.
        if radius==0
            region.thetaInfimum=0;
        else
            cost=@(x)radius^2/2*(speed^2*x.^3+acceleration^2*x.^5);
            hi=1/max(speedScale,accelScale);
            region.thetaInfimum=1/fzero(@(x)cost(x)-heading,[0,2*hi]);
        end
        return
    end
    options=observerInternal.globalSolverOptions(inputs.solver);
    yalmip('clear');
    P=sdpvar(3,3,'symmetric');t=sdpvar(1);
    powers=sdpvar(4,1);w2=powers(1);w3=powers(2);w4=powers(3);w5=powers(4);
    partial=double(inputs.allowPartialPlanarBlocks);
    % A positive change of variable t=scale/theta keeps the same cones and
    % prevents ill-conditioned divisions as the physical yaw bound tends to zero.
    scale=max([rate,speedScale,accelScale]);
    ratio=rate/scale;
    lv=[radius*speed/scale;radius*ratio*partial;0];
    la=[(radius*acceleration/scale)/scale;0;radius*ratio^2*partial];
    ell=sdpvar(3,1);
    motion=(w3*(lv*lv.')+w5*(la*la.'))/(2*scale);
    constraints=[P>=0,t>=0,[w2,t;t,1]>=0,[w3,w2;w2,t]>=0, ...
        [w4,w2;w2,1]>=0,[w5,w3;w3,t]>=0,diag(ell)>=motion,ell(1)<=heading];
    entry=[position;-inputs.lambda*ratio^2*w2-ell(2);-inputs.lambda*ratio^4*w4-ell(3)];
    target=diag([entry;entry]);
    result=optimize([constraints,observerInternal.translationDriftForm(P,0)<=target, ...
        observerInternal.translationDriftForm(P,1)<=target],-t,options);
    optimum=value(t);
    assert(result.problem==0 && isfinite(optimum) && optimum>0, ...
        'VehicleLocalization:HighGainRegionSolve','Cannot resolve the normalized boundary: %s.',result.info);
    region.thetaInfimum=scale/optimum;
    region.maxScaledYawRate=rate/region.thetaInfimum;
end
