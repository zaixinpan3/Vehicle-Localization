function estimate=integrate(data,cfg,lateral,L,window)
% Shared time integration for the map observer and synthetic innovation tests.
    if nargin<5,window=0;end
    geometry=window>0;
    h=data.highRate;t=h.time(:);n=numel(t);
    assert(n>=2 && all(isfinite(t)) && all(diff(t)>0), ...
        'VehicleLocalization:InvalidSyncClock','Require an increasing frame clock.');
    assert(isfield(lateral,'time') && isequal(lateral.time(:),t), ...
        'VehicleLocalization:AlignedLateralRequired','Supply lateral estimates on the frame clock.');
    assert(all(isfield(lateral,{'lateralVelocity'})), ...
        'VehicleLocalization:AlignedLateralRequired', ...
        'Supply the upstream lateral velocity.');
    reportedLateral=lateral;
    if isfield(lateral,'minimumDesignSpeedMps')
        lateral=globalObserverMotionMeasurements(lateral,lateral.measurements.longitudinalSpeed,lateral.measurements.yawRate);
        low=lateral.lowSpeedMeasurement;
        h.longitudinalSpeed(low)=lateral.longitudinalSpeed(low);
    end
    [upstreamRate,rateValid]=observerInternal.upstreamYawRate(lateral);
    velocityRows=motionValidity(h,'bodyVelocityValid',n,2);
    upstreamValid=motionValidity(lateral,'velocityValid',n,1);
    if iscolumn(velocityRows)
        velocityRows=repmat(velocityRows & upstreamValid,1,2);
    else
        velocityRows(:,2)=velocityRows(:,2) & upstreamValid;
    end
    accelerationRows=motionValidity(h,'bodyAccelerationValid',n,2);
    if iscolumn(accelerationRows)
        accelerationRows=repmat(accelerationRows,1,2);
    end
    velocityValid=all(velocityRows,2);accelerationValid=all(accelerationRows,2);
    fields=["longitudinalSpeed","longitudinalAcceleration","lateralAcceleration"];
    active=[velocityRows(:,1),accelerationRows];
    for j=1:numel(fields)
        name=fields(j);valid=active(:,j);
        assert(numel(h.(name))==n && all(isfinite(h.(name)(valid))), ...
            'VehicleLocalization:InvalidFullInput','Invalid aligned motion.');
        h.(name)=h.(name)(:);h.(name)(~valid)=0;
    end
    vy=lateral.lateralVelocity(:);
    assert(numel(vy)==n && all(isfinite(vy(velocityRows(:,2)))), ...
        'VehicleLocalization:InvalidFullInput','Invalid aligned lateral output.');
    vy(~velocityRows(:,2))=0;lateral.lateralVelocity=vy;
    G=gnssPositionSource(data,t);
    heading=localizationSupport.headingMeasurements(data,t,cfg);
    poseValid=G.valid & heading.valid;
    overlapDiagnostics=struct('evaluated',false(n,1),'available',false(n,1),'similarity',nan(n,1),'score',nan(n,1), ...
        'minimumGramEigenvalue',nan(n,1),'seconds',nan(n,1),'gradient',nan(n,3), ...
        'channels',{cell(n,1)});
    overlapDiagnostics.annealing=cell(n,1);
    alignment=struct('bodyOffset',[0;0],'bodyCovariance',zeros(2),'headingStdRad',0);
    if isfield(cfg.gnss,'outputPoint'),alignment=cfg.gnss.outputPoint;end
    recoveredHeading=nan(n,1);
    if any(G.valid & ~heading.valid & velocityValid & rateValid)
        if ~isfield(cfg.gnss,'positionStdM')
            defaults=mncavFullObserverConfig();cfg.gnss.positionStdM=defaults.gnss.positionStdM;
        end
        twist=[h.longitudinalSpeed,lateral.lateralVelocity,upstreamRate];
        recoveredHeading=observerInternal.displacementHeading(t,G,heading.valid, ...
            twist,velocityValid & rateValid,alignment.bodyOffset,cfg.gnss.positionStdM);
    end
    angularObservation=heading.heading;
    recovered=isfinite(recoveredHeading);
    angularObservation(recovered)=recoveredHeading(recovered);
    angularValid=heading.valid | recovered;
    headingWeight=ones(n,1);
    if isfield(heading,'headingStdRad') && any(heading.valid)
        scale=cfg.gnss.headingErrorScaleRad;
        validateattributes(scale,{'numeric'},{'scalar','real','finite','positive'});
        % Relative weight against the receiver's calibrated angular error scale.
        % This conditions the measurement before the fixed-gain joint update.
        sigma=heading.headingStdRad(heading.valid);
        headingWeight(heading.valid)=(scale./hypot(scale,sigma)).^2;
    end
    [continuous,cfg]=localizationSupport.designFullObserverGains(cfg);
    lidarInjection=continuous.lidarMatched;
    stateCount=8;
    poseJacobian=zeros(3,stateCount);poseJacobian(1,1)=1;poseJacobian(2,4)=1;poseJacobian(3,7)=1;
    linearOutput=zeros(4,stateCount);
    linearOutput(1:3,:)=poseJacobian;
    linearOutput(4,8)=1;
    T=continuous.toPhysical;theta=continuous.theta;P=continuous.P;
    mode="endpoint"; % Preserve the behavior of configurations predating secants.
    if isfield(cfg,'lidarAnnealing'),mode=string(cfg.lidarAnnealing);end
    validateattributes(mode,{'string'},{'scalar'});
    mustBeMember(mode,["secant","localSecant","endpoint"]);
    mapGain=P\poseJacobian.';
    poseGain=poseJacobian*T*mapGain;
    scaledHeadingDrift=zeros(stateCount);scaledHeadingDrift(7,8)=theta;
    design=struct('kind',"nominal-fusion-joint-implicit",'continuousDesign',continuous, ...
        'lidarMatched',lidarInjection,'lidarJumpCertificate',"Implicit locally affine fixed-metric contraction", ...
        'designRoute',continuous.designRoute, ...
        'sampledSystemCertified',false);
    x=cfg.initialState;
    assert(ismember(numel(x),[7,stateCount]) && all(isfinite(x)),'VehicleLocalization:FullInitializationRequired', ...
        'Supply an explicit common initial state.');x=x(:);
    if numel(x)==7,x(8)=0;end
    z=zeros(n,stateCount);correction=zeros(n,4);
    yawCorrection=zeros(n,1);gnssPosition=nan(n,2);
    headingInnovation=nan(n,1);
    rateInnovation=nan(n,1);
    lidarStrength=nan(n,1);maximumRate=0;
    lidarAudits=cell(n,1);poseGrams=zeros(3,3,n);lidarIncrements=zeros(n,stateCount);
    intrinsicStates=zeros(n,stateCount);invariantAudits=cell(n,1);
    gramBounds=nan(n,3);poseGramDenominator=ones(n,1);
    lidarPoseSupport=struct('rank',zeros(n,1),'minimumStrength',zeros(n,1), ...
        'fullPoseSupported',false(n,1),'headingStrengthAfterPosition',zeros(n,1), ...
        'headingSupported',false(n,1),'precisionMeetsFloor',false(n,1), ...
        'correctionApplied',false(n,1),'sourceValid',false(n,1));
    if geometry
        poseInfo=zeros(3,3,n);
        motionRows=[velocityRows,accelerationRows,rateValid];
    end
    for k=1:n
        dt=0;if k>1,dt=t(k)-t(k-1);end
        if geometry
            poseInfo(:,:,k)=diag(double([G.valid(k),G.valid(k),heading.valid(k)*headingWeight(k)]));
        end
        speed=h.longitudinalSpeed(k);vy=lateral.lateralVelocity(k);
        rate=x(8);
        maximumRate=max(maximumRate,abs(rate));
        x=localizationSupport.predict(x,dt,cfg);
        intrinsicStates(k,:)=x.';
        observation=linearOutput*x;
        antennaYaw=x(7);
        if angularValid(k)
            difference=angularObservation(k)-x(7);
            headingInnovation(k)=atan2(sin(difference),cos(difference));
            % Use the same quality-conditioned short arc for heading and lever arm.
            antennaYaw=x(7)+headingWeight(k)*headingInnovation(k);
            observation(3)=antennaYaw;
        end
        if G.valid(k)
            gnssPosition(k,:)=localizationSupport.correctGnssOutputPoint(G.values(k,:),[],antennaYaw,alignment);
            observation(1:2)=gnssPosition(k,:).';
        end
        if rateValid(k)
            observation(4)=upstreamRate(k);rateInnovation(k)=upstreamRate(k)-x(8);
        end
        rows=[G.valid(k),G.valid(k),angularValid(k),rateValid(k)];
        Cg=linearOutput(rows,:);observation=observation(rows);
        Kg=continuous.linearOutputGain(:,rows);
        linearResidual=observation-Cg*x;
        packet=localizationSupport.measurements(speed,vy,h.longitudinalAcceleration(k), ...
            h.lateralAcceleration(k),velocityRows(k,:),accelerationRows(k,:),cfg);
        [Q,motionResidual,motionAudit]=localizationSupport.linearizeMotion(x,packet,continuous,cfg);
        K=T\Kg;motionGain=P\Q.';
        B=K*(Cg*T)+motionGain*Q-scaledHeadingDrift;
        b=K*linearResidual+motionGain*motionResidual;
        anchor=zeros(stateCount,1);
        lidarStep=zeros(stateCount,1);lidarLoss=zeros(stateCount);
        if L.valid(k)
            anchor=(eye(stateCount)+dt*B)\(dt*b);
            mapPose=poseJacobian*(x+T*anchor);
            if L.name=="overlapGradient"
                timer=tic;
                [measurement,native,heat]=L.evaluate(k,mapPose);
                if dt>0 && ~isempty(measurement.sharedClasses)
                    % The secant metric uses C*L, independent of the sampled response.
                    mobility=[];
                    if mode~="secant"
                        mobility=poseJacobian*T*((eye(stateCount)+dt*B)\(dt*mapGain));
                    end
                    [measurement,anchor,trace]=observerInternal.annealQuery( ...
                        measurement,native,heat,anchor,mobility,poseJacobian*T,poseGain,mode);
                    mapPose=measurement.linearizationPose;
                    overlapDiagnostics.annealing{k}=trace;
                end
                measurement.seconds=toc(timer);
            else
                measurement=L.evaluate(k,mapPose);
            end
            assert(~isfield(measurement,'pose') && (isfield(measurement,'gradient') || isfield(measurement,'residual')), ...
                'VehicleLocalization:ExternalLidarPose','LiDAR feedback must be evaluated at the query pose.');
            if isfield(measurement,'similarity') && isfield(measurement,'channels')
                overlapDiagnostics.evaluated(k)=true;overlapDiagnostics.available(k)=measurement.available;
                overlapDiagnostics.similarity(k)=measurement.similarity;overlapDiagnostics.seconds(k)=measurement.seconds;
                overlapDiagnostics.score(k)=measurement.score;
                overlapDiagnostics.minimumGramEigenvalue(k)=measurement.minimumGramEigenvalue;
                overlapDiagnostics.gradient(k,:)=measurement.gradient.';
                overlapDiagnostics.channels{k}=measurement.channels;
                L.valid(k)=measurement.available;
            end
        end
        if L.valid(k)
            % Keep the raw cost gradient in the overlap diagnostics.
            projected=isfield(measurement,'secantCorrection');
            if projected
                measurement.gradient=measurement.gradient-measurement.secantCorrection;
            end
            [lidarStep,audit,lidarLoss]=localizationSupport.computeLidarMatchedCorrection(measurement,mapPose,poseJacobian, ...
                lidarInjection,StepSize=dt,Discretization="implicit");
            assert(audit.jumpNonexpansive,'VehicleLocalization:LidarJumpCertificateFailed', ...
                'The numerical LiDAR jump failed its fixed-metric energy check.');
            if projected,audit.representation="secantProjectedGradient";end
            lidarAudits{k}=audit;poseGrams(:,:,k)=audit.gram.matrix;
            S=audit.gram.matrix;poseGramDenominator(k)=audit.gram.denominator;
            gramBounds(k,:)=[min(eig(S(1:2,1:2))),S(3,3),norm(S(1:2,3))]/poseGramDenominator(k);
            support=localizationSupport.lidarPoseSupport(audit.gram,cfg);
            for name=string(fieldnames(support)).'
                lidarPoseSupport.(name)(k)=support.(name);
            end
            lidarPoseSupport.correctionApplied(k)=(support.rank>0 || projected) && dt>0;
            lidarStrength(k)=audit.gram.minimumEigenvalue;
        end
        % The native map model is centered at the selected query. Its affine
        % intercept contributes lidarLoss*anchor to the joint equation.
        % Apply the frozen LiDAR resolvent using its thin SVD.
        lidarTransition=eye(stateCount)-lidarLoss;
        delta=(eye(stateCount)+dt*lidarTransition*B)\(T\lidarStep+dt*lidarTransition*b+lidarLoss*anchor);
        onboard=dt*(b-B*delta);
        x=x+T*delta;
        gnssRate=Kg([1,4],:)*(linearResidual-(Cg*T)*delta);
        motionAudit.normalizedCorrection=dt*motionGain*(motionResidual-Q*delta);
        invariantAudits{k}=motionAudit;
        if L.valid(k)
            % Attribute the physical increment at the common implicit solution.
            lidarIncrements(k,:)=(T*(delta-onboard)).';
            rateCorrection=audit.continuousCorrection;
            if dt>0,rateCorrection=lidarIncrements(k,:).'/dt;end
            correction(k,3:4)=rateCorrection([1,4]).';yawCorrection(k)=rateCorrection(7);
        end
        assert(all(isfinite(x)),'VehicleLocalization:NonfiniteObserver','Synchronous update became nonfinite.');
        correction(k,1:2)=gnssRate.';
        z(k,:)=x.';
        if geometry && L.valid(k)
            % Transport the frozen scan curvature to the corrected heading.
            angle=x(7)-mapPose(3);
            U=[cos(angle),-sin(angle),0;sin(angle),cos(angle),0;0,0,1];
            poseInfo(:,:,k)=poseInfo(:,:,k)+U*measurement.alignedCurvature*U.';
        end
    end
    lidarPoseSupport.sourceValid=L.valid;
    estimate=struct('time',t,'z',z(:,1:7),'pose',[z(:,[1,4]),wrap(z(:,7))], ...
        'position',z(:,[1,4]),'velocity',z(:,[2,5]),'acceleration',z(:,[3,6]), ...
        'heading',wrap(z(:,7)),'headingUnwrapped',z(:,7),'lateral',reportedLateral,'observer',design);
    measuredSpeed=hypot(h.longitudinalSpeed(:),lateral.lateralVelocity(:));
    speedInterval=[0,cfg.iss.maximumSpeed];
    speedInDomain=velocityValid & measuredSpeed>=speedInterval(1) & measuredSpeed<=speedInterval(2);
    measuredInnovation=headingInnovation;measuredInnovation(~heading.valid)=NaN;
    estimate.diagnostics=struct('gnssPoseValid',poseValid,'lidarValid',logical(L.valid(:)),'positionCorrection',correction, ...
        'gnssPositionAtObserverPoint',gnssPosition, ...
        'yawCorrection',yawCorrection, ...
        'lidarMatched',{lidarAudits},'poseGram',poseGrams,'poseGramDenominator',poseGramDenominator, ...
        'lidarIncrement',lidarIncrements, ...
        'lidarGramBounds',gramBounds, ...
        'independentHeadingValid',heading.valid, ...
        'independentHeadingInnovation',measuredInnovation,'headingMeasurementWeight',headingWeight, ...
        'recoveredHeading',recoveredHeading, ...
        'observedMotionEnvelopeSatisfied', ...
            all(velocityValid) && all(accelerationValid) ...
            && all(speedInDomain) ...
            && all(hypot(h.longitudinalAcceleration(:),h.lateralAcceleration(:))<=cfg.iss.maximumAcceleration) ...
            && maximumRate<=cfg.maximumBodyYawRate, ...
        'issSpeedInterval',speedInterval,'observedSpeedWithinIssDomain',speedInDomain, ...
        'zeroSpeedCertified',false,'minimumLidarStrength',lidarStrength,'gnssPositionValid',G.valid, ...
        'maximumBodyYawRate',maximumRate, ...
        'rateEnvelopeSatisfied',maximumRate<=cfg.maximumBodyYawRate, ...
        'packetCounts',struct('gnssValid',nnz(G.valid | heading.valid),'gnssInvalid',nnz(~(G.valid | heading.valid)), ...
        'lidarValid',nnz(L.valid),'lidarInvalid',nnz(~L.valid), ...
        'bodyVelocityValid',nnz(velocityValid),'bodyAccelerationValid',nnz(accelerationValid)), ...
        'localizationUpdates',n-1, ...
        'nominalOutputRateHz',1/median(diff(t)),'referenceUsed',false, ...
        'lidarChannel',L.name,'lidarAnnealing',mode, ...
        'lidarOverlap',overlapDiagnostics, ...
        'lidarPoseSupport',lidarPoseSupport, ...
        'motionOutputValidity',struct('bodyVelocity',velocityValid, ...
            'bodyAcceleration',accelerationValid,'bodyVelocityRows',velocityRows, ...
            'bodyAccelerationRows',accelerationRows), ...
        'allTheoremHypothesesVerified',false,'sampledSystemCertified',false, ...
        'scope',"Sampled implementation of the common continuous-time design. The certificate assumes a compact operating set and a lower bound on total pose feedback. Frame diagnostics report measured motion and sampled LiDAR center precision. Synchronization is offline.");
    estimate.internalState=z;estimate.yawRate=z(:,8);
    estimate.diagnostics.intrinsicPrediction=intrinsicStates;
    estimate.diagnostics.invariantOutputs=invariantAudits;
    estimate.diagnostics.invariantOutputNames=["bodyLongitudinalVelocity","bodyLateralVelocity", ...
        "bodyLongitudinalAcceleration","bodyLateralAcceleration"];
    estimate.diagnostics.intrinsicPredictionUsesImu=false;
    estimate.diagnostics.yawRateFeedbackSource="upstreamMotionPacket";
    estimate.diagnostics.upstreamYawRateValid=rateValid;
    estimate.diagnostics.upstreamYawRateInnovation=rateInnovation;
    estimate.diagnostics.packetCounts.upstreamYawRateValid=nnz(rateValid);
    estimate.diagnostics.actualOverlapCertified=false;
    certificate=continuous.continuousCertificate.verification;
    estimate.diagnostics.operatingSet=certificate.operatingSet;
    estimate.diagnostics.nominalFusionLmiVerified=certificate.nominalFusionLmiVerified;
    singleComponent=xor(velocityRows(:,1),velocityRows(:,2)) | xor(accelerationRows(:,1),accelerationRows(:,2));
    estimate.diagnostics.motionModesCovered=continuous.continuousCertificate.design.inputs.allowPartialPlanarBlocks || ~any(singleComponent);
    estimate.diagnostics.directionalLossLmiVerified=certificate.directionalLoss.lmiVerified && estimate.diagnostics.motionModesCovered;
    if isfield(certificate,'motionDissipation')
        motion=certificate.motionDissipation;
        [covered,index]=ismember([velocityRows,accelerationRows,rateValid],motion.masks,'rows');
        margins=nan(n,1);
        margins(covered)=motion.margin(index(covered));
    else
        % The directional remainder certificate gives one margin for every admitted mask.
        margins=repmat(continuous.continuousCertificate.design.lambda,n,1);
        if ~continuous.continuousCertificate.design.inputs.allowPartialPlanarBlocks
            margins(singleComponent)=NaN;
        end
    end
    estimate.diagnostics.fixedGainMotionDecayMargin=margins;
    if geometry
        % Count independent receiver headings only. A recovered chord adds
        % no independent heading measurement to the window diagnostic.
        estimate.diagnostics.poseInformation=poseInfo;
        estimate.diagnostics.informationWindow=poseInformationWindows(t,z(:,[1,4]),poseInfo, ...
            motionRows(:,[1,2,5]),window);
    end
    estimate.diagnostics.allAuxiliaryOutputsAvailable=velocityValid & accelerationValid;
    estimate.diagnostics.auxiliaryAvailabilityContractSatisfied= ...
        ~certificate.allAuxiliaryOutputsRequired || all(estimate.diagnostics.allAuxiliaryOutputsAvailable);
end

function valid=motionValidity(h,name,n,columns)
    valid=true(n,1);
    if ~isfield(h,name),return;end
    mask=h.(name);
    if isvector(mask) && numel(mask)==n
        mask=mask(:);
    end
    assert(size(mask,1)==n && (iscolumn(mask) || isequal(size(mask),[n,columns])) ...
        && all(ismember(mask(:),[0,1])), ...
        'VehicleLocalization:InvalidMotionValidity','Invalid motion availability dimensions or values.');
    valid=logical(mask);
end

function s=gnssPositionSource(data,t)
    n=numel(t);s=struct('valid',false(n,1),'values',nan(n,2),'availableAt',t);
    if ~isfield(data,'gnss'),return;end
    a=data.gnss;
    assert(isfield(a,'delay') && isequal(a.delay,0),'VehicleLocalization:FullZeroDelayRequired','Declare zero perception delay.');
    assert(isequal(a.time(:),t),'VehicleLocalization:SynchronousInputsRequired','Source clocks must equal the localization clock.');
    assert(isequal(size(a.position),[n,2]) && numel(a.valid)==n && all(ismember(a.valid,[0,1])), ...
            'VehicleLocalization:InvalidFullSource','Invalid position packet dimensions.');
    s.valid=logical(a.valid(:));s.values=a.position;
    if isfield(a,'sourceRightTime')
        right=a.sourceRightTime(:);
        assert(numel(right)==n && all(isfinite(right(s.valid))) && all(right(s.valid)>=t(s.valid)), ...
            'VehicleLocalization:InvalidFullSource','Valid GNSS interpolation endpoints must cover the frame.');
        s.availableAt(s.valid)=right(s.valid);
    end
    assert(isreal(s.values) && all(isfinite(s.values(s.valid,:)),'all'), ...
            'VehicleLocalization:InvalidFullSource','Valid position packets must be finite.');
end

function x=wrap(x)
    x=atan2(sin(x),cos(x));
end
