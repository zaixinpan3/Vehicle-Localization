function [region,theta]=regionalGain(cfg,needBoundary,needOperatingGain)
% Solve only the requested regional boundary or strict interior problem.
    setupVehicleLocalization();
    inputs=localizationSupport.invariantInputs(cfg);
    floors=min(localizationSupport.poseSourceBounds(cfg),[],2);
    position=2*floors(1)-inputs.lambda-inputs.mapCurvatureLoss;
    heading=2*floors(3)-inputs.lambda-inputs.mapCurvatureLoss;
    rate=inputs.bodyYawRateBound;
    region=struct('thetaInfimum',Inf,'maxScaledYawRate',0);
    theta=[];
    if position<=0 || heading<=0
        assert(~needOperatingGain,'VehicleLocalization:InfeasibleInvariantDesign','No positive pose reserve.');
        return
    end
    radius=inputs.headingRadiusRad;
    speed=inputs.iss.maximumSpeed/2;
    acceleration=inputs.iss.maximumAcceleration/2;
    speedScale=((radius*speed)^2/(2*heading))^(1/3);
    accelScale=((radius*acceleration)^2/(2*heading))^(1/5);
    scale=max([rate,speedScale,accelScale]);
    if rate==0
        % At zero rate the chain permits arbitrary finite derivative losses.
        % Only the infimum heading loss can constrain the boundary.
        if scale==0
            region.thetaInfimum=0;
            theta=inputs.lambda; % Scale convention when the balance objective is unbounded.
        else
            % y=scale/theta bounds both positive roots by one.
            v=(speedScale/scale)^3;
            a=(accelScale/scale)^5;
            if needBoundary
                region.thetaInfimum=scale/fzero(@(y)v*y^3+a*y^5-1,[0,1]);
            end
            if needOperatingGain
                theta=scale/fzero(@(y)4*v*y^3+6*a*y^5-1,[0,1]);
            end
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
    ratio=rate/scale;
    lv=[radius*speed/scale;radius*ratio*partial;0];
    la=[(radius*acceleration/scale)/scale;0;radius*ratio^2*partial];
    ell=sdpvar(3,1);
    motion=(w3*(lv*lv.')+w5*(la*la.'))/(2*scale);
    constraints=[P>=0,t>=0,[w2,t;t,1]>=0,[w3,w2;w2,t]>=0, ...
        [w4,w2;w2,1]>=0,[w5,w3;w3,t]>=0,diag(ell)>=motion,ell(1)<=heading];
    entry=[position;-inputs.lambda*ratio^2*w2-ell(2);-inputs.lambda*ratio^4*w4-ell(3)];
    target=diag([entry;entry]);
    atZero=target-observerInternal.translationDriftForm(P,0);
    atLimit=target-observerInternal.translationDriftForm(P,1);
    if needBoundary
        result=optimize([constraints,atZero>=0,atLimit>=0],-t,options);
        optimum=value(t);
        assert(result.problem==0 && isfinite(optimum) && optimum>0, ...
            'VehicleLocalization:HighGainRegionSolve','Cannot resolve the normalized boundary: %s.',result.info);
        region.thetaInfimum=scale/optimum;
        region.maxScaledYawRate=rate/region.thetaInfimum;
    end
    if ~needOperatingGain,return;end
    slack=sdpvar(1);quality=sdpvar(1);
    % Balance inverse gain and strict endpoint reserve in the normalized SDP.
    interior=[constraints,[t,quality;quality,slack]>=0, ...
        P>=slack*eye(3),heading-ell(1)>=slack, ...
        atZero>=slack*eye(6),atLimit>=slack*eye(6)];
    result=optimize(interior,-quality,options);
    theta=scale/value(t);
    assert(ismember(result.problem,[0,4]) && value(slack)>0 && ...
        isfinite(theta) && theta>0 && (~needBoundary || theta>region.thetaInfimum) && ...
        min(eig(value(P)))>0 && min(eig(value(atZero)))>0 && min(eig(value(atLimit)))>0 && value(ell(1))<heading, ...
        'VehicleLocalization:InfeasibleInvariantDesign','No strict operating gain recovered: %s.',result.info);
end
