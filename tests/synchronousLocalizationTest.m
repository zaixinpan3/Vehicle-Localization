classdef (SharedTestFixtures={freshObserverGainsFixture}) synchronousLocalizationTest < matlab.unittest.TestCase
% synchronousLocalizationTest Low-rate input and observer behavior.
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));setupVehicleLocalization;
        end
    end
    methods (Test)
        function straightMotionIsPreserved(testCase)
            f=fixture();r=run(f);
            testCase.verifyEqual(r.position,[8*r.time,zeros(size(r.time))],AbsTol=1e-10);
            testCase.verifyEqual(r.diagnostics.localizationUpdates,numel(r.time)-1);
        end
        function allInnovationsSolveOneFrozenEquation(testCase)
            f=fixture(.1);f.cfg.initialState=[.1;5;0;-.2;1;0;.15;.1];
            I=[4,0,1;0,3,0;1,0,2];f.data.lidar.information=repmat(I,1,1,2);
            r=run(f);x=r.diagnostics.intrinsicPrediction(2,:).';
            d=r.observer.continuousDesign;T=d.toPhysical;P=d.P;h=.1;E=eye(8);
            C=E([1,4,7,8],:);Cp=C(1:3,:);A=E(:,7)*E(8,:);
            [value,H]=localizationSupport.outputs(x,f.cfg);
            N=diag(d.theta.^[-1,-1,-2,-2]);
            Q=N*H*(T/d.theta);K=T\d.linearOutputGain;
            y=[.8;0;0;0];ym=[8;0;0;0];yl=y(1:3);
            feedbackGram=I;
            D=P*(K*C-T\A)*T+Q.'*Q+d.theta*Cp.'*feedbackGram*Cp;
            b=P*K*(y-C*x)+Q.'*N*(ym-value)/d.theta+Cp.'*feedbackGram*(yl-Cp*x);
            expected=x+T*((P+h*D)\(h*b));
            testCase.verifyEqual(r.internalState(2,:).',expected,AbsTol=1e-9);
        end
        function queryUsesTheCurrentOnboardCorrection(testCase)
            f=fixture(.1);
            f.cfg.initialState=[.3;6;0;-.2;.8;0;.12;.1];
            onboard=f;onboard.data=rmfield(onboard.data,'lidar');
            base=run(onboard);
            anchor=base.internalState(2,[1,4,7]).';
            testCase.verifyGreaterThan(norm(anchor-base.diagnostics.intrinsicPrediction(2,[1,4,7]).'),1e-4);
            f.data.lidar.evaluateResidual=@(k,pose) anchoredResidual(testCase,k,pose,anchor);
            fused=run(f);
            testCase.verifyTrue(fused.diagnostics.lidarValid(2));
        end
        function asynchronousSourceIsRejected(testCase)
            f=fixture();f.data.gnss.time(2)=.11;
            testCase.verifyError(@()run(f),'VehicleLocalization:SynchronousInputsRequired');
        end
        function missingChannelDoesNotWaitForTheOther(testCase)
            f=fixture();f.data.gnss.valid(5:end)=false;f.data.gnss.position(5:end,:)=NaN;
            r=run(f);testCase.verifyEqual(~r.diagnostics.gnssPoseValid(5:end) & r.diagnostics.lidarValid(5:end),true(17,1));
            testCase.verifyEqual(r.position(:,1),8*r.time,AbsTol=1e-10);
        end
        function invalidLidarDoesNotCreateAPredictedMeasurement(testCase)
            f=fixture();f.data.lidar.valid(5:end)=false;f.data.lidar.pose(5:end,:)=NaN;
            r=run(f);testCase.verifyEqual(r.diagnostics.gnssPoseValid(5:end) & ~r.diagnostics.lidarValid(5:end),true(17,1));
            testCase.verifyEqual(r.diagnostics.positionCorrection(5:end,3:4),zeros(17,2),AbsTol=0);
        end
        function bothMissingUseOnlyStateDynamics(testCase)
            f=fixture();f.data.gnss.valid(:)=false;f.data.lidar.valid(:)=false;r=run(f);
            testCase.verifyEqual(r.position(:,1),8*r.time,AbsTol=1e-10);
            testCase.verifyEqual(r.diagnostics.gnssPoseValid | r.diagnostics.lidarValid,false(21,1));
        end
        function noFutureFrameChangesThePast(testCase)
            f=fixture();a=run(f);f.data.gnss.position(12:end,:)=100;f.data.lidar.pose(12:end,:)=100;b=run(f);
            testCase.verifyEqual(a.z(1:11,:),b.z(1:11,:),AbsTol=0);
        end
        function implicitLidarJumpsRemainNonexpansive(testCase)
            f=fixture();f.data=rmfield(f.data,'gnss');f.cfg.initialState(4)=.2;r=run(f);
            for k=2:numel(r.time)
                testCase.verifyTrue(r.diagnostics.lidarMatched{k}.jumpNonexpansive);
            end
            testCase.verifyLessThan(abs(r.position(end,2)),.01);
            testCase.verifyFalse(r.observer.sampledSystemCertified);
        end
        function curbOnlyCannotCorrectLongitudinalError(testCase)
            f=fixture(5);f.data=rmfield(f.data,'gnss');f.cfg.initialState(1)=2;
            f.cfg.initialState(4)=.2;
            f.data.lidar.information=repmat(diag([0,100,100]),1,1,numel(f.data.highRate.time));
            r=run(f);
            base=f;base.cfg.initialState(1)=0;plain=run(base);
            testCase.verifyEqual(r.position(:,1)-plain.position(:,1),2*ones(size(r.time)),AbsTol=1e-11);
            testCase.verifyEqual(r.velocity,plain.velocity,AbsTol=1e-12);
            testCase.verifyLessThan(abs(r.position(end,2)),.002);
            testCase.verifyEqual(r.diagnostics.lidarMatched{end}.gram.rank,2);
        end
        function translationYawCrossTermsReachTheRuntime(testCase)
            f=fixture();f.data=rmfield(f.data,'gnss');f.cfg.initialState(1)=.2;
            f.data.lidar.information=repmat([100,0,20;0,100,0;20,0,100],1,1,21);
            r=run(f);
            testCase.verifyLessThan(r.headingUnwrapped(2),0);
            testCase.verifyGreaterThan(abs(r.diagnostics.poseGram(1,3,2)),0);
            testCase.verifyTrue(r.diagnostics.lidarMatched{2}.jumpNonexpansive);
        end
        function zeroInformationIsAValidZeroCorrection(testCase)
            f=fixture();f.data.lidar.information=zeros(3,3,21);a=run(f);
            f.data=rmfield(f.data,'lidar');b=run(f);
            testCase.verifyEqual(a.z,b.z,AbsTol=0);
        end
        function runtimeResidualProviderUsesTheIntrinsicPrediction(testCase)
            f=fixture(5);f.cfg.initialState(4)=.2;
            f.data.lidar.evaluateResidual=@lineResidual;
            r=run(f);
            testCase.verifyEqual(r.diagnostics.lidarMatched{2}.representation,"predictedPoseResidual");
            testCase.verifyLessThan(abs(r.position(end,2)),.002);
        end
        function alignmentNeedsOnlyLateralVelocity(testCase)
            f=unaligned();
            f.data.lidar.time=f.data.lidar.time+.005;
            f.data.lidar.time(end)=1.995;
            f.lateral.sideSlipAngleRate=.2*f.lateral.time;
            [~,l,~]=syntheticObserver.align(f.data,f.lateral,f.cfg);
            testCase.verifyFalse(isfield(l,'sideSlipAngle'));
            testCase.verifyFalse(isfield(l,'sideSlipAngleRate'));
            testCase.verifyEqual(l.lateralVelocity,zeros(size(l.time)),AbsTol=1e-12);
        end
        function stateUsesOnlyOneLowRateSolve(testCase)
            f=fixture();r=run(f);
            testCase.verifyFalse(isfield(f.cfg,'maximumIntegrationStep'));
            testCase.verifyEqual(r.diagnostics.localizationUpdates,numel(r.time)-1);
        end
        function delayedSourceRejected(testCase)
            f=fixture();f.data.lidar.delay=.1;
            testCase.verifyError(@()run(f),'VehicleLocalization:FullZeroDelayRequired');
        end
        function alignmentRetainsRealLidarAndReportsWaiting(testCase)
            f=unaligned();[d,~,m]=syntheticObserver.align(f.data,f.lateral,f.cfg);
            testCase.verifyEqual(d.lidar.pose,f.data.lidar.pose,AbsTol=0);
            testCase.verifyEqual(d.gnss.position(:,1),8*d.highRate.time,AbsTol=1e-12);
            testCase.verifyEqual(m.maximumGnssWaitSeconds,.01,AbsTol=1e-12);
            testCase.verifyFalse(m.motionModelMeasurementExtrapolation);
        end
        function alignmentCannotBridgeMissingMeasurements(testCase)
            f=unaligned();f.data.gnss.valid(:)=false;
            [d,~,~]=syntheticObserver.align(f.data,f.lateral,f.cfg);
            testCase.verifyFalse(any(d.gnss.valid));
            testCase.verifyTrue(all(isnan(d.gnss.position),'all'));
        end
        function alignmentDoesNotExtrapolatePastFinalGnss(testCase)
            f=unaligned();f.data.gnss.time(end)=f.data.gnss.time(end)-.011;
            [d,~,~]=syntheticObserver.align(f.data,f.lateral,f.cfg);
            testCase.verifyFalse(d.gnss.valid(end));
        end
        function alignmentRejectsWideGnssBrackets(testCase)
            f=unaligned();f.cfg.synchronization.gnssMaximumBracket=.005;
            [d,~,~]=syntheticObserver.align(f.data,f.lateral,f.cfg);
            testCase.verifyFalse(any(d.gnss.valid));
        end
        function alignmentRequiresBothBracketsForEachBodyRow(testCase)
            f=unaligned();t=f.data.highRate.time;
            f.data.highRate.bodyAccelerationValid=[true(size(t)),t>=.02];
            target=[.01;.015;.02];
            aligned=observerInternal.alignFrameClock(f.data,f.lateral,f.cfg,target);
            testCase.verifyEqual(aligned.highRate.bodyAccelerationValid, ...
                logical([1,0;1,0;1,1]));
        end
        function alignmentDoesNotRestoreWithdrawnLpvAiding(testCase)
            f=unaligned();f.lateral.velocityValid=f.lateral.time<1;
            [~,l,~]=syntheticObserver.align(f.data,f.lateral,f.cfg);
            testCase.verifyTrue(all(l.velocityValid(l.time<0.9)));
            testCase.verifyFalse(any(l.velocityValid(l.time>=1)));
        end
        function malformedInformationRejected(testCase)
            f=fixture();f.data.lidar.information(3,3,3)=-1;
            testCase.verifyError(@()run(f),'VehicleLocalization:InvalidFullSource');
        end
        function turningDiscretizationConvergesWithSmallerSteps(testCase)
            coarse=turning(.1);fine=turning(.05);a=run(coarse);b=run(fine);
            fineError=norm(b.position(end,:)-fine.truth(end,:));
            coarseError=norm(a.position(end,:)-coarse.truth(end,:));
            numericalFloor=8*eps(max(1,norm(fine.truth(end,:))));
            testCase.verifyLessThanOrEqual(fineError,max(numericalFloor,coarseError));
            testCase.verifyLessThan(max(abs(a.heading-coarse.data.highRate.time*.2)),.02);
        end
        function missingPreparedLateralInputIsRejected(testCase)
            f=fixture();f.lateral=struct();
            testCase.verifyError(@()run(f),'VehicleLocalization:AlignedLateralRequired');
        end
    end
end


function m=anchoredResidual(testCase,k,pose,anchor)
    if k==2,testCase.verifyEqual(pose,anchor,AbsTol=1e-12);end
    m=lineResidual(k,pose);
end

function m=lineResidual(~,pose)
    points=[-2,0;0,0;2,0];
    m=localizationSupport.buildLidarLineMeasurement(points,points,repmat([0,1],3,1),pose,100*ones(3,1));
end



function f=turning(step)
    f=fixture();t=(0:step:2).';z=zeros(size(t));n=numel(t);r=.2;v=8;
    f.truth=[v/r*sin(r*t),v/r*(1-cos(r*t))];
    f.data.highRate=struct('time',t,'longitudinalSpeed',v+z,'longitudinalAcceleration',z, ...
        'lateralAcceleration',v*r+z,'yawRate',r+z);
    f.lateral=struct('time',t,'lateralVelocity',z,'yawRate',r+z,'sideSlipAngleRate',z);
    f.data.gnss=struct('time',t,'heading',r*t,'position',f.truth,'valid',true(n,1),'information',repmat(1e6*eye(2),1,1,n),'delay',0);
    f.data.lidar=struct('time',t,'pose',[f.truth,r*t],'valid',true(n,1),'information',repmat(1e6*eye(3),1,1,n),'delay',0);
    f.cfg.initialState=[0;v;0;0;0;v*r;0];
end

function f=fixture(duration)
    arguments
        duration (1,1) double=2
    end
    t=(0:.1:duration).';z=zeros(size(t));n=numel(t);
    h=struct('time',t,'longitudinalSpeed',8+z,'longitudinalAcceleration',z,'lateralAcceleration',z,'yawRate',z);
    lateral=struct('time',t,'lateralVelocity',z,'yawRate',z,'sideSlipAngleRate',z);
    g=struct('time',t,'heading',z,'position',[8*t,z],'valid',true(n,1),'information',repmat(1e6*eye(2),1,1,n),'delay',0);
    l=struct('time',t,'pose',[8*t,z,z],'valid',true(n,1),'information',repmat(1e6*eye(3),1,1,n),'delay',0);
    cfg=freshObserverTestConfig();cfg.gnss.outputPoint=struct('bodyOffset',[0;0],'bodyCovariance',zeros(2),'headingStdRad',0);cfg.initialState=[0;8;0;0;0;0;0];
    cfg=freshObserverTestConfig(cfg);
    f=struct('data',struct('highRate',h,'gnss',g,'lidar',l),'lateral',lateral,'cfg',cfg);
end

function r=run(f)
    r=syntheticObserver.run(f.data,f.cfg,LateralInputs=f.lateral);
end

function f=unaligned()
    f=fixture();t=(0:.01:2).';z=zeros(size(t));
    f.data.highRate=struct('time',t,'longitudinalSpeed',8+z,'longitudinalAcceleration',z,'lateralAcceleration',z,'yawRate',z);
    f.lateral=struct('time',t,'lateralVelocity',z,'yawRate',z,'sideSlipAngleRate',z);
    g=(-.01:.02:2.01).';n=numel(g);
    f.data.gnss=struct('time',g,'heading',zeros(n,1),'position',[8*g,zeros(n,1)],'valid',true(n,1), ...
        'information',repmat(1e6*eye(2),1,1,n),'delay',0);
end
