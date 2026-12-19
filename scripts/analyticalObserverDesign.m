function bounds=analyticalObserverDesign(cfg,options)
% Analytical bounds on the strict regional gain infimum, without an SDP.
%   b = analyticalObserverDesign(cfg) evaluates two scalar thresholds.
%   PosePenalty and MotionPenalty multiply squared physical output errors
%   in the energy inequality. Inf leaves the corresponding penalty free.
    arguments
        cfg (1,1) struct=mncavFullObserverConfig()
        options.PosePenalty (1,1) double {mustBeReal,mustBePositive}=Inf
        options.MotionPenalty (1,1) double {mustBeReal,mustBePositive}=Inf
    end
    in=localizationSupport.invariantInputs(cfg);
    floor=min(localizationSupport.poseSourceBounds(cfg),[],2);
    reserve=2*floor-in.mapCurvatureLoss-in.lambda-1/options.PosePenalty;
    h=reserve(1);H=reserve(3);R=in.bodyYawRateBound;
    lower=[21.226;119.240];upper=[21.252;119.362];
    bounds=struct('lower',Inf,'upper',Inf,'penalties',options);
    if min(h,H)>0
        bounds.lower=threshold(lower);
        bounds.upper=threshold(upper);
    end

    function limit=threshold(moment)
        if R==0 && isinf(options.MotionPenalty) && (in.headingRadiusRad==0 || ...
                (in.iss.maximumSpeed==0 && in.iss.maximumAcceleration==0))
            limit=0;return
        end
        hi=1;
        while ~admitted(hi,R,moment)
            hi=2*hi;
            assert(isfinite(hi),'VehicleLocalization:AnalyticalGain','Scale overflow.');
        end
        while admitted(hi/2,R,moment) && hi>realmin,hi=hi/2;end
        lo=hi/2;
        for k=1:55
            mid=(hi+lo)/2;
            if admitted(mid,R,moment),hi=mid;else,lo=mid;end
        end
        if isequal(moment,lower),limit=lo;else,limit=hi;end
    end

    function ok=admitted(scale,rateBound,moment)
        % Physical powers avoid division by the rate in the zero-rate limit.
        d=in.headingRadiusRad;
        powers=scale.^[-3,-5];
        denom=2-(1+d^2)/options.MotionPenalty*powers;
        ok=false;
        if any(denom<=0) || any(~isfinite(powers)),return;end
        L=[in.iss.maximumSpeed/2,in.iss.maximumAcceleration/2; ...
           rateBound,0;0,rateBound^2];
        U=L*diag(d^2*powers./denom)*L.';
        D=H-U(1,1);c=U(2:3,1);
        cost=in.lambda*(rateBound/scale).^[2;4]+diag(U(2:3,2:3));
        f=h-cost.'*moment;
        ok=D>0 && f>(c.'*sqrt(moment))^2/D;
    end
end
