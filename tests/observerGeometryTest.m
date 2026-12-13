classdef observerGeometryTest < matlab.unittest.TestCase
    properties (TestParameter)
        partial={true,false}
    end
    methods (TestClassSetup)
        function paths(tc)
            root=fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            setupVehicleLocalization();
        end
    end
    methods (Test)
        function analyticalBoundsContainIndependentSolve(tc,partial)
            cfg=mncavFullObserverConfig(DesignOverride=struct('allowPartialPlanarBlocks',partial));
            [region,theta]=globalObserverHighGainRegion(cfg);
            cfg.invariantObserver.theta=theta;
            [b,ready]=analyticalObserverDesign(cfg);
            tc.verifyEqual(region.analytical,b);
            tc.verifyLessThan(b.lower,region.thetaInfimum);
            tc.verifyGreaterThan(b.upper,region.thetaInfimum);
            tc.verifyLessThan(b.upper/b.lower,1.00062);
            tc.verifyTrue(localizationSupport.runtime(ready).continuousCertificate.verification.certified);
            tc.verifyEqual(ready.invariantDesign.construction,"interior");
        end
        function resynthesisDistinguishesAutomaticAndSpecifiedScales(tc)
            [~,cfg]=analyticalObserverDesign();
            initial=cfg.invariantObserver.theta;
            cfg.maximumBodyYawRate=2*cfg.maximumBodyYawRate;
            [b,changed]=analyticalObserverDesign(cfg);
            tc.verifyGreaterThan(changed.invariantObserver.theta,initial);
            tc.verifyEqual(changed.invariantObserver.theta,1.6*b.upper);
            changed.invariantObserver.theta=2*b.upper;
            [~,specified]=analyticalObserverDesign(changed);
            tc.verifyEqual(specified.invariantObserver.theta,2*b.upper);
            tc.verifyEqual(specified.invariantDesign.scaleSelection,"specified");
        end
        function nearBoundaryUsesUniversalWitness(tc)
            cfg=mncavFullObserverConfig();
            cfg.invariantObserver.theta=analyticalObserverDesign(cfg).upper*1.01;
            [~,ready]=analyticalObserverDesign(cfg);
            tc.verifyEqual(ready.invariantDesign.construction,"boundary");
            tc.verifyTrue(ready.invariantDesign.verification.certified);
        end
        function zeroRateAndZeroRadius(tc)
            cfg=mncavFullObserverConfig(DesignOverride=struct('headingRadiusRad',0));
            cfg.maximumBodyYawRate=0;
            [b,ready]=analyticalObserverDesign(cfg);
            tc.verifyEqual([b.lower,b.upper],[0,0]);
            tc.verifyTrue(ready.invariantDesign.verification.certified);
        end
        function unobservableFloorExcludesEveryGain(tc)
            cfg=mncavFullObserverConfig();
            cfg.iss.minimumPositionStrength=.001;
            tc.verifyEqual(analyticalObserverDesign(cfg).upper,Inf);
        end
        function stricterSupplyCostsGain(tc)
            cfg=mncavFullObserverConfig();
            [b,ready]=analyticalObserverDesign(cfg,PosePenalty=16,MotionPenalty=16);
            tc.verifyGreaterThan(b.lower,analyticalObserverDesign(cfg).upper);
            tc.verifyGreaterThan(ready.invariantDesign.penaltyMargin,0);
            tc.verifyTrue(ready.invariantDesign.verification.certified);
        end
        function supportLimitsRemainFinite(tc)
            c=struct('weight',[.4;.6],'selfSupport',[99;0],'supportHessianBound',[20;20]);
            [loss,m]=calibratedMapLoss(c,1,0);
            tc.verifyEqual(m{1}(1),.26334038989724,AbsTol=1e-12);
            tc.verifyEqual(m{1}(2),(sqrt(11)-1)^2,AbsTol=1e-12);
            tc.verifyLessThan(loss,50/(1+.4*99));
        end
        function fixedPointRemainsAmbiguous(tc)
            t=(0:.25:1).';p=[t,zeros(5,1)];
            D=repmat([1,0,0;0,1,0],1,1,5);
            D(2,3,:)=1-t;
            W=poseInformationWindows(t,p,pagemtimes(D,'transpose',D,'none'),true(5,3),1);
            tc.verifyEqual(W.gram(:,:,end)*[0;-1;1],zeros(3,1),AbsTol=1e-14);
            tc.verifyFalse(W.uniformBoundVerified);
        end
        function movingFixesRevealHeadingAndTrackCoverage(tc)
            t=[0;.2;.6;1];p=[t,zeros(4,1)];
            mask=logical([1 1 0;1 0 1;0 1 1;1 1 1]);
            W=poseInformationWindows(t,p,repmat(diag([1,1,0]),1,1,4),mask,.9);
            tc.verifyTrue(all(isnan(W.minimumEigenvalue(1:3))));
            tc.verifyGreaterThan(W.minimumEigenvalue(end),0);
            tc.verifyEqual(W.bodyCoverageSeconds(end,:),[.5,.5,.8],AbsTol=1e-14);
        end
        function fullAlignedCurvatureMatchesScoreDerivative(tc)
            cloud=mixture();
            cfg=overlapGradientConfig();cfg.alignedGeometry=true;
            [p,eval]=localizationSupport.evaluateOverlapGradient(cloud,cloud,zeros(3,1),cfg);
            steps=eye(3)*1e-5;
            J=[difference(eval,steps(:,1)),difference(eval,steps(:,2)),difference(eval,steps(:,3))];
            tc.verifyEqual(p.alignedCurvature,J,AbsTol=2e-7);
            tc.verifyGreaterThan(min(eig(p.alignedCurvature-p.fieldGram)),-1e-10);
            tc.verifyGreaterThan(min(eig(2*p.fieldGram-p.alignedCurvature)),-1e-10);
        end
        function centerRotationAndMetricRemainVisible(tc)
            [data,lat,cfg]=motionless();
            estimate=runFullLocalizationObserver(data,cfg,LateralInputs=lat,MetricDiscount=.4,InformationWindow=.2);
            d=estimate.diagnostics;
            tc.verifyGreaterThan(d.poseInformation(3,3,1),0);
            tc.verifyTrue(all(isfinite(estimate.internalState),'all'));
            tc.verifyFalse(d.nominalFusionLmiVerified || d.sampledSystemCertified);
            tc.verifyGreaterThan(min(d.metricReciprocalCondition),0);
            tc.verifyGreaterThan(norm(diff(d.metricReciprocalCondition)),0);
            tc.verifyEqual(d.informationWindow.bodyCoverageSeconds(end,:),[.2,.2,.2],AbsTol=1e-14);
            tc.verifyEqual(d.lidarValid,data.lidarOverlap.valid);
        end
        function headingAfterBlindIntervalUsesPreviousInformation(tc)
            [data,lat,cfg]=motionless();
            data=rmfield(data,'lidarOverlap');
            t=lat.time;dt=t(2)-t(1);discount=.4;
            data.highRate.bodyVelocityValid=false(size(t));
            data.highRate.bodyAccelerationValid=false(size(t));
            lat.yawRateValid=false(size(t));
            data.gnssHeading=struct('time',t,'heading',.03*ones(size(t)),'valid',t>0,'delay',0);
            estimate=runFullLocalizationObserver(data,cfg,LateralInputs=lat,MetricDiscount=discount);
            % Exact physical angular flow on the first unobserved interval.
            theta=cfg.invariantObserver.theta;
            T=diag([theta,theta^2]);
            G=theta*(T\cfg.invariantDesign.P(7:8,7:8)/T);
            E=exp(-discount*dt)*[1,-dt;0,1];
            gain=(E.'*G*E)\[1;0];
            expected=(eye(2)+dt*(gain*[1,0]-[0,1;0,0]))\(dt*gain*.03);
            tc.verifyEqual(estimate.internalState(2,7:8).',expected,AbsTol=1e-12);
            tc.verifyGreaterThan(norm(expected),0);
        end
        function diagnosticLeavesExistingTrajectoryUntouched(tc)
            [data,lat,cfg]=motionless();
            cfg.initialState(7)=.03;
            a=runFullLocalizationObserver(data,cfg,LateralInputs=lat);
            b=runFullLocalizationObserver(data,cfg,LateralInputs=lat,InformationWindow=.2);
            tc.verifyEqual(b.internalState,a.internalState);
            tc.verifyEqual(b.diagnostics.poseGram,a.diagnostics.poseGram);
        end
    end
end

function out=difference(f,h)
    plus=f(h);minus=f(-h);
    out=(plus.gradient-minus.gradient)/(2*norm(h));
end

function cloud=mixture()
    c=struct('mean',[0,0;1.3,-.1],'covariance',cat(3,[1,.1;.1,.2],[.3,-.1;-.1,.5]), ...
        'semanticName',["curb";"curb"],'mixtureWeight',[.6;.4],'repeatability',ones(2,1),'numComponents',2);
    cloud=struct('components',c,'frameCalibration',lidarFrameCalibrationConfig());
end

function [data,lat,cfg]=motionless()
    [~,cfg]=analyticalObserverDesign();
    cfg.initialState=zeros(8,1);
    t=(0:.1:.5).';z=zeros(size(t));
    data.highRate=struct('time',t,'longitudinalSpeed',z,'longitudinalAcceleration',z,'lateralAcceleration',z);
    lat=struct('time',t,'lateralVelocity',z,'yawRate',z);
    data.lidarOverlap=struct('map',mixture(),'sources',{repmat({mixture()},numel(t),1)}, ...
        'valid',logical([1;1;0;0;1;1]));
end
