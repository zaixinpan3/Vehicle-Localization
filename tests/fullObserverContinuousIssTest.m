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
            testCase.verifyFalse(isfield(d,'motionRetention'));
            testCase.verifyFalse(isfield(d.verification,'motionDissipation'));
            options=observerInternal.globalSolverOptions(cfg.invariantObserver.solver);
            modes=observerInternal.motionDissipation(d,cfg,options);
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
        function directionalMarginFindsInteriorRate(testCase)
            % Synthetic lifted LMI using the actual drift and nonzero coupling.
            % Its endpoint eigenvalues both exceed the trial margin 0.74.
            [base,linear,quadratic,p3]=directionalFixture();
            eigenvalue=@(x) min(eig(base+x*linear+x^2*quadratic));
            [xRef,minimum]=fminbnd(eigenvalue,0,1,optimset('TolX',1e-12));
            [bound,x]=observerInternal.motionRateMargin(base,linear,quadratic,p3,2);
            testCase.verifyGreaterThan(min(eigenvalue(0),eigenvalue(1)),.74);
            testCase.verifyLessThan(minimum,.74);
            testCase.verifyEqual(bound,minimum,AbsTol=3e-9);
            testCase.verifyEqual(x,xRef,AbsTol=2e-5);
            testCase.verifyEqual(eigenvalue(-x),minimum,AbsTol=3e-9);
            % Shifting away the trial margin makes the interior LMI indefinite.
            shifted=observerInternal.motionRateMargin(base-.74*eye(10),linear,quadratic,p3,2);
            testCase.verifyLessThan(shifted,0);
        end

        function reflectionSdpRecoversTheInteriorLimitedMargin(testCase)
            [base,linear,quadratic,p3]=directionalFixture();
            cfg=freshObserverTestConfig();
            options=observerInternal.globalSolverOptions(cfg.invariantObserver.solver);
            lambda=sdpvar(1);
            cones=observerInternal.motionIntervalConstraints(base-lambda*eye(10),linear,quadratic);
            result=optimize(cones,-lambda,options);
            testCase.verifyEqual(result.problem,0);
            verified=observerInternal.motionRateMargin(base,linear,quadratic,p3,2);
            testCase.verifyEqual(value(lambda),verified,AbsTol=2e-7);
            testCase.verifyLessThan(value(lambda),.74);
            modes=observerInternal.motionDissipation(cfg.invariantDesign,cfg,options);
            m=modes.masks;
            both=xor(m(:,1),m(:,2)) & xor(m(:,3),m(:,4));
            testCase.verifyEqual(nnz(both),8);
            solve=modes.optimization;
            testCase.verifyEqual(solve.masks,m);
            testCase.verifyLessThan(max(abs(solve.solverObjective(both)-modes.margin(both))),2e-6);
            testCase.verifyGreaterThan(min(modes.margin(both)-modes.zeroPlanarCreditMargin(both)),1e-3);
        end

        function jointMetricProtectsModeAndPoseFloors(testCase)
            cfg=mncavFullObserverConfig(DesignOverride=struct('metricObjective',"spectralCeiling"));
            c=freshObserverTestConfig(cfg);
            design=c.invariantDesign;
            testCase.assertTrue(design.metricOptimization.accepted);
            metrics=design.verification;
            testCase.verifyLessThan(metrics.maximumEigenvalueP,design.metricOptimization.referenceSpectralCeiling);
            testCase.verifyGreaterThanOrEqual(metrics.motionDissipation.margin+1e-7,design.metricOptimization.referenceModeMargins);
            testCase.verifyTrue(metrics.motionDissipation.budgetsValid);
            support=design.metricOptimization.referencePoseEnergyPerRadiusSquared;
            blocks={design.P(1:3,1:3),design.P(7:8,7:8)};
            for i=1:2
                e=zeros(size(blocks{i},1),1);e(1)=1;
                testCase.verifyGreaterThanOrEqual(1/(e.'*(blocks{i}\e)),support(i)*(1-1e-7));
            end
            % Both partial blocks at the declared radius require a positive budget.
            row=find(all(metrics.motionDissipation.masks==[1 0 1 0 1],2));
            design.motionMaskBudgets(row,:)=0;
            checked=localizationSupport.verifyInvariantDesign(design,c);
            testCase.verifyFalse(checked.certified);
            incomplete=rmfield(design,'motionRetention');
            checked=localizationSupport.verifyInvariantDesign(incomplete,c);
            testCase.verifyFalse(checked.certified);
            c.invariantObserver.metricObjective="regional";
            testCase.verifyError(@()localizationSupport.runtime(c),'VehicleLocalization:StaleInvariantDesign');
        end

        function aSingleCreditPreservesTheIsotropicMinimum(testCase)
            [base,linear,quadratic,p3]=directionalFixture();
            base(4:6,4:6)=base(1:3,1:3);
            full=observerInternal.motionRateMargin(base,linear,quadratic,p3,0);
            base(2,2)=base(2,2)+.6;
            endpoint=observerInternal.motionRateMargin(base,linear,quadratic,p3,1);
            quartic=observerInternal.motionRateMargin(base,linear,quadratic,p3,2);
            testCase.verifyEqual([endpoint,quartic],[full,full],AbsTol=3e-9);
        end

        function degenerateRatePolynomialsKeepTheirEndpointMargins(testCase)
            fixed=3*eye(10);slope=zeros(10);slope(1,6)=1;slope(6,1)=1;
            curvature=zeros(10);curvature(6,6)=1;
            [bound,~]=observerInternal.motionRateMargin(fixed,slope,curvature,[0;0;1],2);
            testCase.verifyEqual(bound,(7-sqrt(5))/2,AbsTol=3e-9);
            zero=observerInternal.motionRateMargin(fixed,zeros(10),zeros(10),[0;0;1],2);
            testCase.verifyEqual(zero,3,AbsTol=1e-12);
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

function [base,linear,quadratic,p3]=directionalFixture()
    P=[2.59,-2.85,.30;-2.85,5.37,-.90;.30,-.90,.22];
    p3=P(:,3);
    upperRate=1.55;
    drift0=observerInternal.translationDriftForm(P,0);
    Q=diag([5.72;3.47;3.26;5.72;-.10;6.68])-drift0;
    coupling=.25*kron(eye(2),p3);
    base=[Q,zeros(6,2),coupling;zeros(2,6),8*eye(2),1.5*eye(2); ...
        coupling.',1.5*eye(2),6*eye(2)];
    linear=blkdiag(drift0-observerInternal.translationDriftForm(P,upperRate,0),zeros(4));
    quadratic=blkdiag(drift0-observerInternal.translationDriftForm(P,0,upperRate^2),zeros(4));
end
