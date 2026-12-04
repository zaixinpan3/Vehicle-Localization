classdef (SharedTestFixtures={freshObserverGainsFixture}) nominalFusionDesignTest < matlab.unittest.TestCase
% One nominal fusion solve and explicit limits of the certificate.
    properties (TestParameter)
        dt={.05,.1}
    end
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));setupVehicleLocalization;
        end
    end
    methods (Test)
        function scaleDependsOnTheConfiguredDomain(testCase)
            cfg=mncavFullObserverConfig();
            testCase.verifyEmpty(cfg.invariantObserver.theta);
            ready=freshObserverTestConfig(cfg);
            region=globalObserverHighGainRegion(cfg);
            testCase.verifyGreaterThan(ready.invariantObserver.theta,region.thetaInfimum);
            testCase.verifyEqual(ready.invariantDesign.scaleSelection,"sdp");
            ready.maximumBodyYawRate=2*cfg.maximumBodyYawRate;
            [changed,resolved]=synthesizeMncavInvariantDesign(ready);
            testCase.verifyNotEqual(changed.inputs.theta,ready.invariantObserver.theta);
            testCase.verifyEqual(resolved.invariantObserver.theta,changed.inputs.theta);
            testCase.verifyTrue(changed.verification.certified);
        end
        function metricDeterminesEveryLinearColumn(testCase)
            c=freshObserverTestConfig();d=c.invariantDesign;r=localizationSupport.runtime(c);
            E=eye(8);theta=r.theta;
            testCase.verifyEqual(r.linearOutputGain(:,1:3),r.toPhysical*(d.P\E(:,[1,4,7])),AbsTol=1e-13);
            testCase.verifyEqual(r.linearOutputGain(:,4),(r.toPhysical/theta^2)*(d.P\E(:,8)),AbsTol=1e-13);
            testCase.verifyEqual(d.verification.matrixInequalities,2);
            source=d.verification.nominalFusion.worstEigenvalue;
            testCase.verifyLessThan([source.gnssOnly,source.lidarOnly,source.both],zeros(1,3));
        end
        function excessiveDecayMarginFailsThePoseBound(testCase)
            c=freshObserverTestConfig();d=c.invariantDesign;c.invariantObserver.lambda=2*c.iss.minimumPositionStrength;
            d.lambda=c.invariantObserver.lambda;
            testCase.verifyFalse(localizationSupport.verifyInvariantDesign(d,c).certified);
        end
        function crossedSourceFloorsShareTwoTranslationInequalities(testCase)
            c=mncavFullObserverConfig();
            for floors=[.25,1.1;1.1,1.2;1,1].'
                c.iss.minimumPositionStrength=floors(1);
                c.iss.minimumHeadingStrength=floors(2);
                cfg=freshObserverTestConfig(c);v=cfg.invariantDesign.verification;
                testCase.verifyEqual(v.matrixInequalities,2);
                testCase.verifyLessThan(max(struct2array(v.nominalFusion.worstEigenvalue)),0);
            end
        end
        function freeMetricBoundarySeparatesStrictGainTests(testCase)
            c=mncavFullObserverConfig(DesignOverride=struct('mapCurvatureLoss',0,'headingRadiusRad',0));
            region=globalObserverHighGainRegion(c);
            testCase.verifyEqual(region.thetaInfimum,0.894936,AbsTol=2e-5);
            testCase.verifyEqual(region.maxScaledYawRate*region.thetaInfimum,c.maximumBodyYawRate,AbsTol=1e-14);
            c.invariantObserver.theta=.894;
            testCase.verifyError(@()synthesizeMncavInvariantDesign(c),'VehicleLocalization:InfeasibleInvariantDesign');
            c.invariantObserver.theta=.895;
            cfg=freshObserverTestConfig(c);
            verifyPhysicalDomain(testCase,cfg);
        end
        function directionalBoundaryAndRecoveredMetric(testCase)
            c=mncavFullObserverConfig();
            region=globalObserverHighGainRegion(c);
            testCase.verifyEqual(region.thetaInfimum,0.9504622,AbsTol=2e-5);
            c.invariantObserver.theta=.948;
            testCase.verifyError(@()synthesizeMncavInvariantDesign(c),'VehicleLocalization:InfeasibleInvariantDesign');
            c.invariantObserver.theta=.953;
            ready=freshObserverTestConfig(c);
            verifyPhysicalDomain(testCase,ready);
            d=ready.invariantDesign;
            d.motionBudget=zeros(3,1);
            v=localizationSupport.verifyInvariantDesign(d,c);
            testCase.verifyTrue(v.nominalFusionLmiVerified);
            testCase.verifyFalse(v.directionalLoss.lmiVerified);
        end
        function lossInputsIdentifyTheMetricAndHistoricalDesign(testCase)
            c=freshObserverTestConfig();
            for field=["mapCurvatureLoss","headingRadiusRad","allowPartialPlanarBlocks"]
                changed=c;
                if field=="allowPartialPlanarBlocks"
                    changed.invariantObserver.(field)=false;
                else
                    changed.invariantObserver.(field)=0;
                end
                testCase.verifyError(@()localizationSupport.runtime(changed),'VehicleLocalization:StaleInvariantDesign');
            end
            c.invariantObserver=rmfield(c.invariantObserver,{'mapCurvatureLoss','headingRadiusRad','allowPartialPlanarBlocks'});
            testCase.verifyError(@()localizationSupport.runtime(c),'VehicleLocalization:StaleInvariantDesign');
            testCase.verifyEqual(globalObserverHighGainRegion(c).thetaInfimum,.894936,AbsTol=2e-5);
        end
        function uniformLossUsesTheFixedGainInBothGainRanges(testCase)
            cfg=mncavFullObserverConfig();inputs=localizationSupport.invariantInputs(cfg);
            for theta=[.6,1,4,40]
                [~,~,b]=observerInternal.directionalLoss(inputs,theta);
                expected=inputs.headingRadiusRad^2/(2*theta)*(1+ ...
                    inputs.iss.maximumSpeed^2/(4*theta^2)+inputs.iss.maximumAcceleration^2/(4*theta^4));
                testCase.verifyEqual(b,expected*ones(3,1),RelTol=2e-15);
            end
        end
        function finiteCouplingChangesCompletionAndZeroRateNeedsOneLmi(testCase)
            c=mncavFullObserverConfig();
            c.iss.maximumAcceleration=12;c.iss.maximumSpeed=30;
            cfg=freshObserverTestConfig(c);
            verifyPhysicalDomain(testCase,cfg);
            c.maximumBodyYawRate=0;c.invariantObserver.theta=4;
            cfg=freshObserverTestConfig(c);
            testCase.verifyEqual(cfg.invariantDesign.verification.matrixInequalities,1);
            boundary=globalObserverHighGainRegion(c).thetaInfimum;
            testCase.verifyGreaterThan(boundary,0);
            smallRate=c;smallRate.maximumBodyYawRate=1e-5;
            testCase.verifyEqual(globalObserverHighGainRegion(smallRate).thetaInfimum,boundary,AbsTol=3e-4);
            c.invariantObserver.theta=.999*boundary;
            testCase.verifyError(@()synthesizeMncavInvariantDesign(c),'VehicleLocalization:InfeasibleInvariantDesign');
            c.invariantObserver.theta=1.001*boundary;
            testCase.verifyTrue(freshObserverTestConfig(c).invariantDesign.verification.certified);
            c.invariantObserver.headingRadiusRad=0;
            testCase.verifyEqual(globalObserverHighGainRegion(c).thetaInfimum,0);
            verifyPhysicalDomain(testCase,cfg);
        end
        function zeroRateSelectionUsesTheHeadingReserve(testCase)
            cfg=mncavFullObserverConfig();
            cfg.maximumBodyYawRate=0;
            cfg.invariantObserver.mapCurvatureLoss=0;
            z=cfg.invariantObserver;
            floor=min(localizationSupport.poseSourceBounds(cfg),[],2);
            H=2*floor(3)-z.lambda;
            for bounds=[15,2;0,2;15,0;0,0].'
                cfg.iss.maximumSpeed=bounds(1);
                cfg.iss.maximumAcceleration=bounds(2);
                [region,theta]=globalObserverHighGainRegion(cfg);
                beta=z.headingRadiusRad^2*bounds.^2/8;
                if any(beta)
                    x=1/theta;
                    testCase.verifyEqual(4*beta(1)*x^3+6*beta(2)*x^5,H,AbsTol=1e-11);
                    testCase.verifyGreaterThan(theta,region.thetaInfimum);
                else
                    testCase.verifyEqual([region.thetaInfimum,theta],[0,z.lambda]);
                end
            end
            cfg.iss.maximumAcceleration=2;
            testCase.verifyEqual(localizationSupport.fusionVertices(cfg),zeros(1,4));
            state=[0;1;2;0;2;1;.3;1.2];
            predicted=localizationSupport.predict(state,.1,cfg);
            testCase.verifyEqual(predicted([3,6]),state([3,6]),AbsTol=1e-14);
            cfg.invariantObserver.headingRadiusRad=0;
            d=freshObserverTestConfig(cfg).invariantDesign;
            testCase.verifyTrue(d.verification.certified);
            testCase.verifyFalse(d.verification.operatingSet.positiveHeadingRadius);
        end
        function equalityAtEitherPoseFloorExcludesEveryGain(testCase)
            c=mncavFullObserverConfig();
            for floors=[.25,.8;.9,.1].'
                c.iss.minimumPositionStrength=floors(1);c.iss.minimumHeadingStrength=floors(2);
                c.invariantObserver.lambda=2*min(floors);
                testCase.verifyEqual(globalObserverHighGainRegion(c).thetaInfimum,Inf);
                testCase.verifyError(@()synthesizeMncavInvariantDesign(c),'VehicleLocalization:InfeasibleInvariantDesign');
            end
        end
        function naturallyGnssFreeDowntownUsesTheCommonDesign(testCase)
            downtown=downtownReferenceReplayConfig();
            nominal=mncavFullObserverConfig();
            testCase.verifyEqual(localizationSupport.invariantInputs(downtown.observer), ...
                localizationSupport.invariantInputs(nominal));
            selectedDesign=freshObserverTestConfig(nominal);
            testCase.verifyTrue(selectedDesign.invariantDesign.verification.nominalFusion.coversGnssAbsent);
            testCase.verifyEqual(downtown.rmseTargets.positionM,.1435);
        end
        function operatingSetAssumptionIsNotAnInvariantSetCertificate(testCase)
            [d,~]=selected();v=d.verification;
            testCase.verifyTrue(v.operatingSet.assumedInvariant);
            testCase.verifyFalse(v.operatingSet.invarianceVerified);
            testCase.verifyTrue(v.nominalFusion.coversGnssAbsent);
            testCase.verifyTrue(v.nominalFusion.coversZeroLidarInformation);
            testCase.verifyFalse(isfield(v,'regionalIss'));
        end
        function informativeLidarStillCorrectsAStationaryPose(testCase,dt)
            [data,lateral,c]=constantMotionFixture(0,dt);
            lateral.velocityValid=false(size(lateral.time));
            c.initialState=[.2;.05;0;-.1;-.03;0;.03];
            e=syntheticObserver.run(data,c,LateralInputs=lateral);
            testCase.verifyTrue(all(isfinite(e.internalState),'all'));
            testCase.verifyLessThan(norm(e.position(end,:)),.02);
            testCase.verifyLessThan(abs(e.heading(end)),.001);
            testCase.verifyFalse(e.diagnostics.allTheoremHypothesesVerified);
        end
        function lidarHeadingInnovationCorrectsTheUnmeasuredRate(testCase)
            [data,lateral,c]=constantMotionFixture(0,.1,freshObserverTestConfig());
            lateral.velocityValid=false(size(lateral.time));lateral.yawRateValid=false(size(lateral.time));
            c.initialState=[0;0;0;0;0;0;.03;.05];
            estimate=syntheticObserver.run(data,c,LateralInputs=lateral);
            gain=estimate.observer.continuousDesign.linearOutputGain(:,3);
            delta=estimate.diagnostics.lidarIncrement(2,7:8);
            testCase.verifyGreaterThan(abs(delta(1)),0);
            testCase.verifyEqual(delta(2),gain(8)/gain(7)*delta(1),AbsTol=1e-12);
            testCase.verifyLessThan(abs(estimate.heading(end)),.03);
        end
        function completeGnssOnlyCorrectsThePose(testCase,dt)
            synthetic=mncavFullObserverConfig();
            [data,lateral,c]=constantMotionFixture(5,dt,freshObserverTestConfig(synthetic));
            data=rmfield(data,'lidar');n=numel(lateral.time);
            data.gnss=struct('time',lateral.time, ...
                'heading',zeros(n,1),'position',[5*lateral.time,zeros(n,1)]+c.gnss.outputPoint.bodyOffset(:).', ...
                'information',repmat(1e6*eye(2),1,1,n),'valid',true(n,1),'delay',0);
            c.initialState=[.2;5;0;-.1;0;0;.03];
            e=runFullLocalizationObserver(data,c,LateralInputs=lateral);
            testCase.verifyTrue(all(isfinite(e.internalState),'all'));
            testCase.verifyLessThan(norm(e.position(end,:)-[5*lateral.time(end),0]),.02);
            fprintf('GNSS-ONLY 8 s: dt=%g, heading=%.9g rad (behavioral target .005)\n',dt,abs(e.heading(end)));
            testCase.verifyLessThan(abs(e.heading(end)),.005);
            testCase.verifyTrue(e.diagnostics.nominalFusionLmiVerified);
            testCase.verifyFalse(e.diagnostics.allTheoremHypothesesVerified);
        end
    end
end

function [data,lateral,c]=constantMotionFixture(speed,dt,c)
    t=(0:dt:8).';n=numel(t);zero=zeros(n,1);
    data=struct('highRate',struct('time',t,'longitudinalSpeed',speed+zero, ...
        'longitudinalAcceleration',zero,'lateralAcceleration',zero,'yawRate',zero), ...
        'lidar',struct('time',t,'pose',[speed*t,zero,zero], ...
        'information',repmat(1e6*eye(3),1,1,n),'valid',true(n,1),'delay',0));
    lateral=struct('time',t,'lateralVelocity',zero,'yawRate',zero,'sideSlipAngleRate',zero);
    if nargin<3,[~,c]=selected();end
end

function [d,c]=selected()
    c=freshObserverTestConfig(mncavSmallOffsetObserverConfig());d=c.invariantDesign;
end

function verifyPhysicalDomain(testCase,cfg)
% Evaluate the original real LMI using the physical Jacobian at equal states.
    theta=cfg.invariantObserver.theta;P=cfg.invariantDesign.P;
    T=diag(theta.^[1,2,3,1,2,3,1,2]);E=eye(8);C=E([1,4,7],:);
    bounds=localizationSupport.poseSourceBounds(cfg);
    z=cfg.invariantObserver;partial=double(z.allowPartialPlanarBlocks);
    b=cfg.invariantDesign.motionBudget;
    V=cfg.iss.maximumSpeed/(2*theta);A=cfg.iss.maximumAcceleration/(2*theta^2);
    blocks=[V,partial,0;A,0,partial];
    gram=(z.headingRadiusRad^2/(2*theta))*(blocks.'*blocks);
    testCase.verifyGreaterThanOrEqual(min(eig(diag(b)-gram)),-1e-12);
    D=z.mapCurvatureLoss*(C.'*C)+diag([0,b(2),b(3),0,b(2),b(3),b(1),0]);
    testCase.verifyEqual(diag(D),cfg.invariantDesign.verification.directionalLoss.diagonal,AbsTol=1e-13);
    stream=RandStream('mt19937ar','Seed',20261126);
    worst=-Inf;
    for r=linspace(-cfg.maximumBodyYawRate,cfg.maximumBodyYawRate,201)
        phi=2*pi*rand(stream);direction=[cos(phi);sin(phi)];
        v=sign(r)*cfg.iss.maximumSpeed*direction;
        a=cfg.iss.maximumAcceleration*[direction(2);-direction(1)];
        state=[0;v(1);a(1);0;v(2);a(2);phi;r];
        F=localizationSupport.secants(state,state,cfg);
        if cfg.maximumBodyYawRate==0
            % The admissible true rate and the saturated predictor rate both vanish.
            F([3,6],:)=0;
        end
        A=(T\F)*T/theta;
        for strength=bounds
            H=P*A+A.'*P-2*C.'*diag(strength)*C+D+cfg.invariantObserver.lambda*E;
            worst=max(worst,max(eig(H)));
        end
    end
    testCase.verifyLessThan(worst,0);
end
