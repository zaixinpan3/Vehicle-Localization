classdef smallOffsetObserverTest < matlab.unittest.TestCase
% Fresh common design and sampled behavior for the temporary assumed geometry.
    properties (Access=private)
        Config
    end
    properties (TestParameter)
        speed={1,3,10,30}
        sourceMode={"gnss","lidar","alternating"}
    end
    methods (TestClassSetup)
        function solveCurrentDesign(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            setupVehicleLocalization;
            [~,testCase.Config]=synthesizeMncavInvariantDesign(mncavSmallOffsetObserverConfig());
        end
    end
    methods (Test)
        function assumedGeometryDoesNotReplaceCalibrationOrReduceNoise(testCase)
            original=mncavFullObserverConfig();c=mncavSmallOffsetObserverConfig();
            testCase.verifyTrue(c.gnss.outputPoint.assumedGeometry);
            testCase.verifyEqual(norm(c.gnss.outputPoint.bodyOffset),.01,AbsTol=1e-14);
            testCase.verifyGreaterThan(norm(original.gnss.outputPoint.bodyOffset),1);
            testCase.verifyEqual(c.gnss.outputPoint.bodyCovariance,original.gnss.outputPoint.bodyCovariance);
            testCase.verifyEqual(c.iss.minimumPositionStrength,original.iss.minimumPositionStrength);
            testCase.verifyEqual(c.iss.minimumHeadingStrength,original.iss.minimumHeadingStrength);
            testCase.verifyFalse(isfield(c,'invariantDesign'));
        end
        function commonCertificateCoversTheDeclaredMovingDomain(testCase)
            c=testCase.Config;v=c.invariantDesign.verification;
            testCase.verifyEqual(v.operatingSet.speedInterval,[0,30]);
            testCase.verifyTrue(v.certified);
            testCase.verifyTrue(v.matchedAuxiliaryGain);
            testCase.verifyTrue(v.operatingSet.assumedInvariant);
            testCase.verifyEqual(v.nominalFusion.vertices,2);
            testCase.verifyLessThan(v.worstVertexEigenvalue,-c.invariantObserver.margin);
            % Request an absolute reserve of 0.01 for the stricter design.
            c.invariantObserver.margin=.01;
            d=synthesizeMncavInvariantDesign(c);
            testCase.verifyLessThanOrEqual(d.verification.worstVertexEigenvalue,-c.invariantObserver.margin);
            testCase.verifyGreaterThanOrEqual(d.verification.minimumEigenvalueP,c.invariantObserver.margin);
        end
        function receiverTransportUsesTheSameGains(testCase)
            c=testCase.Config;original=mncavFullObserverConfig();a=localizationSupport.runtime(c);
            c.gnss.outputPoint=original.gnss.outputPoint;b=localizationSupport.runtime(c);
            testCase.verifyEqual(a.linearOutputGain,b.linearOutputGain);
        end
        function enlargedDomainCannotReuseThisTemporaryDesign(testCase)
            c=testCase.Config;c.iss.maximumSpeed=31;
            testCase.verifyError(@()localizationSupport.runtime(c),'VehicleLocalization:StaleInvariantDesign');
        end
        function movingPoseErrorDecreasesAtOneHundredMilliseconds(testCase,speed,sourceMode)
            [estimate,initialError,finalError]=runScenario(testCase.Config,speed,sourceMode);
            testCase.verifyTrue(all(isfinite(estimate.z),'all'));
            testCase.verifyLessThan(finalError,initialError);
            testCase.verifyFalse(estimate.diagnostics.allTheoremHypothesesVerified);
        end
    end
end

function [estimate,initialError,finalError]=runScenario(cfg,speed,mode)
% Exact synthetic sensor outputs at the assumed point; this is not a replay
% or a test of a real overlap map. Nonzero errors test sampled recovery,
% without claiming they satisfy the conservative continuous ISS sublevel.
    time=(0:.1:40).';n=numel(time);zero=zeros(n,1);
    truth=[speed*time,zero,zero];
    high=struct('time',time,'longitudinalSpeed',speed*ones(n,1), ...
        'longitudinalAcceleration',zero,'lateralAcceleration',zero,'yawRate',zero);
    lateral=struct('time',time,'lateralVelocity',zero,'yawRate',zero,'sideSlipAngleRate',zero);
    gnss=struct('time',time,'heading',truth(:,3),'position',truth(:,1:2)+cfg.gnss.outputPoint.bodyOffset(:).', ...
        'information',repmat(1e6*eye(2),1,1,n),'valid',true(n,1),'delay',0);
    lidar=struct('time',time,'pose',truth,'information',repmat(1e6*eye(3),1,1,n), ...
        'valid',true(n,1),'delay',0);
    switch mode
        case "gnss",lidar.valid(:)=false;
        case "lidar",gnss.valid(:)=false;
        case "alternating"
            gnss.valid=mod((0:n-1).',2)==0;lidar.valid=~gnss.valid;
    end
    cfg.initialState=[.02;speed;0;-.015;0;0;.01;0];
    data=struct('highRate',high,'gnss',gnss,'lidar',lidar);
    estimate=syntheticObserver.run(data,cfg,LateralInputs=lateral);
    % Use the same physical pose norm for every speed and availability case.
    initialError=norm([.02,-.015,.01]);
    finalError=norm([estimate.position(end,:)-truth(end,1:2),estimate.heading(end)]);
    fprintf('SMALL OFFSET REPLAY speed=%g mode=%s dt=0.1 finalPosition=%.9g finalHeading=%.9g ratio=%.9g\n', ...
        speed,mode,norm(estimate.position(end,:)-truth(end,1:2)),abs(estimate.heading(end)),finalError/initialError);
end
