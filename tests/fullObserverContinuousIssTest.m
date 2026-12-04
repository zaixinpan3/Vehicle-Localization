classdef (SharedTestFixtures={freshObserverGainsFixture}) fullObserverContinuousIssTest < matlab.unittest.TestCase
% Continuous intrinsic gain checks; numerical and actual-overlap scope differ.
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));setupVehicleLocalization;
        end
    end
    methods (Test)
        function currentVehicleHasANominalFusionCertificate(testCase)
            d=localizationSupport.designFullObserverGains(freshObserverTestConfig());
            testCase.verifyTrue(d.nominalFusionLmiVerified);
            testCase.verifyLessThan(d.continuousCertificate.verification.worstVertexEigenvalue,0);
        end
        function changedMarginRequiresSynthesis(testCase)
            c=freshObserverTestConfig();c.invariantObserver.lambda=2*c.invariantObserver.lambda;
            testCase.verifyError(@()localizationSupport.runtime(c), ...
                'VehicleLocalization:StaleInvariantDesign');
        end
        function solverClaimCannotReplaceNumericVerification(testCase)
            c=freshObserverTestConfig();h=c.invariantDesign;h.P=100*h.P;h.verification.certified=true;
            v=localizationSupport.verifyInvariantDesign(h,c);testCase.verifyFalse(v.certified);
            testCase.verifyFalse(v.operatingSet.invarianceVerified);
            c.invariantDesign=h;
            testCase.verifyError(@()localizationSupport.designFullObserverGains(c),'VehicleLocalization:InfeasibleInvariantDesign');
        end
        function missingDomainCannotBypassVerification(testCase)
            c=rmfield(freshObserverTestConfig(),'iss');
            testCase.verifyError(@()localizationSupport.designFullObserverGains(c),'VehicleLocalization:MissingFullIssDomain');
        end
        function fixedGainMarginsCoverNonlinearMotionAndSignedDrift(testCase)
            cfg=freshObserverTestConfig();d=cfg.invariantDesign;
            modes=d.verification.motionDissipation;
            testCase.verifySize(modes.masks,[32,5]);
            testCase.verifyGreaterThan(modes.commonMargin,cfg.invariantObserver.lambda);
            testCase.verifyGreaterThanOrEqual(modes.margin+1e-12,modes.zeroPlanarCreditMargin);
            testCase.verifyGreaterThan(modes.retention(end,:),zeros(1,2));
            testCase.verifyEqual(modes.retention(1,:),zeros(1,2));
            testCase.verifyGreaterThan(modes.margin(end),modes.zeroPlanarCreditMargin(end));
            % Test the original residual and Jacobian, before any row rotation.
            theta=cfg.invariantObserver.theta;
            scales=theta.^[1;1;2;2];E=eye(8);C=E([1,4,7],:);
            strength=min(localizationSupport.poseSourceBounds(cfg),[],2);
            stream=RandStream('mt19937ar','Seed',20261204);
            worst=-Inf;
            for j=1:150
                phi=cfg.invariantObserver.headingRadiusRad*(2*rand(stream)-1);
                e=randn(stream,8,1);e(7)=phi;
                truth=randn(stream,8,1);truth(7)=2*pi*rand(stream);
                truth([2,5])=cfg.iss.maximumSpeed*unitDirection(stream);
                truth([3,6])=cfg.iss.maximumAcceleration*unitDirection(stream);
                error=theta.^[0;1;2;0;1;2;0;1].*e;
                estimate=truth-error;
                y=localizationSupport.outputs(truth,cfg);
                [yh,H]=localizationSupport.outputs(estimate,cfg);
                product=[((y-yh)./scales).*((H*error)./scales);e(8)^2];
                rate=cfg.maximumBodyYawRate*(2*rand(stream)-1);
                column=2*(cfg.iss.maximumAcceleration+cfg.maximumBodyYawRate*cfg.iss.maximumSpeed)*unitDirection(stream);
                A=localizationSupport.fusionMatrices(cfg,[rate,rate^2,column.']);
                base=2*e.'*d.P*A*e-(C*e).'*diag(2*strength-cfg.invariantObserver.mapCurvatureLoss)*(C*e);
                values=base-(2/theta)*double(modes.masks)*product+modes.margin*(e.'*e);
                worst=max(worst,max(values));
            end
            testCase.verifyLessThan(worst,0);
        end
        function insufficientGeometryRemainsZeroInformation(testCase)
            c=freshObserverTestConfig();c.initialState=[.2;8;0;-.1;0;0;.02];t=[0;.1];z=zeros(2,1);
            data=struct('highRate',struct('time',t,'longitudinalSpeed',8+z, ...
                'longitudinalAcceleration',z,'lateralAcceleration',z,'yawRate',z));
            data.lidar=struct('time',t,'pose',zeros(2,3),'valid',true(2,1), ...
                'information',zeros(3,3,2),'delay',0);
            lat=struct('time',t,'lateralVelocity',z,'yawRate',z,'sideSlipAngleRate',z);
            r=syntheticObserver.run(data,c,LateralInputs=lat);
            testCase.verifyTrue(r.diagnostics.nominalFusionLmiVerified);
            testCase.verifyFalse(any(r.diagnostics.lidarPoseSupport.precisionMeetsFloor));
            testCase.verifyEqual(r.diagnostics.poseGram,zeros(3,3,2));
            testCase.verifyFalse(r.diagnostics.allTheoremHypothesesVerified);
        end
    end
end

function direction=unitDirection(stream)
    angle=2*pi*rand(stream);direction=[cos(angle);sin(angle)];
end
