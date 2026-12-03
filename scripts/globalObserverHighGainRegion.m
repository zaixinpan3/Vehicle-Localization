function region=globalObserverHighGainRegion(cfg)
% Open base-gain boundary with the regional losses reevaluated at each gain.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
    end
    setupVehicleLocalization();
    inputs=localizationSupport.invariantInputs(cfg);
    floors=min(localizationSupport.poseSourceBounds(cfg),[],2);
    loss=observerInternal.directionalLoss(inputs,Inf);
    position=2*floors(1)-inputs.lambda-loss(1);
    heading=2*floors(3)-inputs.lambda-loss(7);
    region=struct('thetaInfimum',Inf,'maxScaledYawRate',0);
    if position<=0 || heading<=0,return;end

    % Heading requires heading*theta^4 > speedTerm*theta^2 + accelTerm.
    speedTerm=(inputs.headingRadiusRad*inputs.iss.maximumSpeed)^2/8;
    accelTerm=(inputs.headingRadiusRad*inputs.iss.maximumAcceleration)^2/8;
    headingBoundary=sqrt((speedTerm+hypot(speedTerm,2*sqrt(heading*accelTerm)))/(2*heading));
    rate=inputs.bodyYawRateBound;
    if rate==0
        region.thetaInfimum=headingBoundary;
        return
    end
    options=observerInternal.globalSolverOptions(inputs.solver);
    yalmip('clear');
    Q=sdpvar(3,3,'symmetric');
    u=sdpvar(1);w=sdpvar(1);
    drift0=observerInternal.translationDriftForm(Q,0);
    drift1=observerInternal.translationDriftForm(Q,1);
    cones=[Q>=0,u>=0,[w,u;u,1]>=0];
    upper=normalizedBound(inputs.lambda+loss(2));
    bound=upper;
    if headingBoundary>0
        bound=min(upper,(rate/headingBoundary)^2);
    end
    if inputs.allowPartialPlanarBlocks && inputs.headingRadiusRad>0
        % At squared scaled rate x, both the required x and the derivative
        % penalty increase. The feasible interval ends at their crossing.
        if gap(bound)<0
            bound=fzero(@gap,[0,bound]);
        end
    end
    region.thetaInfimum=max(headingBoundary,rate/sqrt(bound));
    region.maxScaledYawRate=rate/region.thetaInfimum;

    function difference=gap(x)
        if x==0
            difference=upper;
        else
            localLoss=observerInternal.directionalLoss(inputs,rate/sqrt(x));
            difference=normalizedBound(inputs.lambda+localLoss(2))-x;
        end
    end

    function optimum=normalizedBound(derivative)
        diagonal=diag([position,-derivative*u,-derivative*w]);
        target=blkdiag(diagonal,diagonal);
        result=optimize([cones,drift0<=target,drift1<=target],-u,options);
        optimum=value(u);
        assert(result.problem==0 && isfinite(optimum) && optimum>0, ...
            'VehicleLocalization:HighGainRegionSolve','Cannot resolve the normalized boundary: %s.',result.info);
    end
end
