function [bounds,ready]=analyticalObserverDesign(cfg,options)
% Analytical bounds on the strict regional gain infimum, without an SDP.
%   b = analyticalObserverDesign(cfg) evaluates two scalar thresholds.
%   [b,ready] = analyticalObserverDesign(cfg) also builds and verifies a
%   constant metric for runFullLocalizationObserver. Set Theta in the factory
%   to choose a scale above b.upper. Otherwise use 1.6 times the upper bound.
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
    if nargout==1,return;end
    assert(~isfield(in,'metricObjective') || in.metricObjective=="regional",'VehicleLocalization:AnalyticalObjective', ...
        'Direct construction supports the regional objective only.');
    theta=in.theta;selection="specified";
    % Recompute a previously automatic scale when the design inputs change.
    if isfield(cfg,'invariantDesign') && isfield(cfg.invariantDesign,'inputs') && ...
            isfield(cfg.invariantDesign.inputs,'theta')
        saved=cfg.invariantDesign;
        if (~isfield(saved,'scaleSelection') || saved.scaleSelection~="specified") && ...
                isequal(theta,saved.inputs.theta)
            theta=[];
        end
    end
    if isempty(theta)
        theta=1.6*bounds.upper;selection="analytical";
        if theta==0,theta=in.lambda;end
    end
    assert(isfinite(theta) && theta>bounds.upper,'VehicleLocalization:AnalyticalGain', ...
        'Choose a finite scale above the analytical upper bound or use SDP synthesis.');
    cfg.invariantObserver.theta=theta;
    % At a vanishing rate use a positive enclosing interval for the
    % normalization. Enlarging the interval only strengthens the test.
    rate=max(R,theta/10);
    while ~admitted(theta,rate,upper)
        assert(rate>R,'VehicleLocalization:AnalyticalGain','Insufficient numerical reserve.');
        rate=max(R,rate/2);
    end
    [~,U,f,D,c]=admitted(theta,rate,upper);
    t=rate/theta;
    z=c.'*sqrt(upper);
    pivot=(D+z^2/f)/2;
    slack=(f-z^2/pivot)/(128*sum(upper));
    ell=diag(U)+[pivot;c*z./(pivot*sqrt(upper))+slack];
    budget=ell./[1;t^2;t^4];
    weights=in.lambda*[t^2;t^4]+ell(2:3);
    [Pp,method]=planar(weights,h,t);
    lambda=in.lambda;
    compliance=0;
    column=[Pp(:,3);zeros(3,1)];
    for u=[0,t]
        Q=kron(eye(2),diag([h;-lambda-budget(2:3)]))-observerInternal.translationDriftForm(Pp,u);
        [F,flag]=chol(Q);
        assert(flag==0,'VehicleLocalization:AnalyticalGain','Planar slack lost precision.');
        compliance=max(compliance,norm(F.'\column)^2);
    end
    g=lambda+(localizationSupport.yawCouplingBound(cfg)/theta^2)^2*compliance;
    H1=H-budget(1);
    a=sqrt(H1*g/3);b=-.55*(g+a^2/H1);
    P=blkdiag(Pp,Pp,[a,b;b,1.1*b^2/a]);
    design=struct('P',P,'lambda',lambda,'inputs',localizationSupport.invariantInputs(cfg), ...
        'scaleSelection',selection,'motionBudget',budget,'solver',"analytical", ...
        'construction',method,'penalties',options);
    % Verify the priced supply and the ordinary runtime certificate separately.
    [~,budgetFlag]=chol(diag(ell)-U);
    margin=Inf;
    for r=[0,R]
        A=localizationSupport.fusionMatrices(cfg,[r,r^2,localizationSupport.yawCouplingBound(cfg),0]);
        diagSlack=[h;-lambda-budget(2:3);h;-lambda-budget(2:3);H1;-lambda];
        S=diag(diagSlack)-P*A-A.'*P;
        margin=min(margin,min(eig((S+S.')/2)));
    end
    design.penaltyMargin=margin;
    design.verification=localizationSupport.verifyInvariantDesign(design,cfg);
    assert(budgetFlag==0 && margin>0 && design.verification.certified, ...
        'VehicleLocalization:AnalyticalGain','Direct metric failed the full endpoint checks.');
    ready=cfg;ready.invariantDesign=design;ready.gainSource="fresh-analytical";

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

    function [ok,U,f,D,c]=admitted(scale,rateBound,moment)
        % Physical powers avoid division by the rate in the zero-rate limit.
        d=in.headingRadiusRad;
        powers=scale.^[-3,-5];
        denom=2-(1+d^2)/options.MotionPenalty*powers;
        ok=false;
        if any(denom<=0) || any(~isfinite(powers)),return;end
        partial=double(in.allowPartialPlanarBlocks);
        L=[in.iss.maximumSpeed/2,in.iss.maximumAcceleration/2; ...
           partial*rateBound,0;0,partial*rateBound^2];
        U=L*diag(d^2*powers./denom)*L.';
        D=H-U(1,1);c=U(2:3,1);
        cost=in.lambda*(rateBound/scale).^[2;4]+diag(U(2:3,2:3));
        f=h-cost.'*moment;
        ok=D>0 && f>(c.'*sqrt(moment))^2/D;
    end
end

function [P,method]=planar(w,h,t)
    % Universal strict witnesses for (h,a,b)=(1,.012,.001),
    % (21.252,1,0) and (119.362,0,1), independent of vehicle parameters.
    loadRatio=max(w./[.012;.001]);
    if loadRatio<=h
        Y=loadRatio*1e-6*[444775,-105201,14755;-105201,31500,-6834;14755,-6834,2306];
        method="interior";
    else
        V=[1273983021,-434978761,78314004;-434978761,173184275,-51370357;78314004,-51370357,29408608];
        A=[8228571806,-2874556561,611782802;-2874556561,1262403393,-471627946;611782802,-471627946,303093358];
        Y=1e-8*(w(1)*V+w(2)*A);
        method="boundary";
    end
    T=diag([1,1/t,1/t^2]);
    P=T*Y*T/t;P=(P+P.')/2;
end
