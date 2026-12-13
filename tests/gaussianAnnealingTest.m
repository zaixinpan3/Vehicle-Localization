classdef gaussianAnnealingTest < matlab.unittest.TestCase
    methods (TestClassSetup)
        function paths(tc)
            root=fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            setupVehicleLocalization();
        end
    end
    methods (Test)
        function semanticLimitRecoversRigidMotion(tc)
            [map,scan,truth]=scene();
            [~,~,heat]=localizationSupport.evaluateOverlapGradient(map,scan,[3;2;.7]);
            tc.verifyEqual(heat.seed,truth,AbsTol=1e-12);
            tc.verifyGreaterThan(numel(heat.widths),1);
            tc.verifyEqual(heat.widths(2:end),heat.widths(1:end-1)/2,AbsTol=1e-13);
            aligned=heat.evaluate(heat.widths(1),truth);
            tc.verifyEqual(aligned.gradient,zeros(3,1),AbsTol=1e-12);
        end
        function broadScoreHasPredictedCentroidCoefficient(tc)
            [map,scan,truth]=scene();
            settings=overlapGradientConfig();
            [~,~,heat]=localizationSupport.evaluateOverlapGradient(map,scan,truth,settings);
            sigma=2000;
            gap=heat.evaluate(sigma,truth).score-heat.evaluate(sigma,truth+[1;0;0]).score;
            rho=1/(pi*settings.localMapRadius^2);
            tc.verifyEqual(16*pi*rho*sigma^4*gap,1,AbsTol=.002);
        end
        function symmetricHeatRecalibratesEveryScale(tc)
            [map,scan,truth]=scene();
            pose=truth+[.1;-.2;.03];
            [~,native,heat]=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            sigma=.6;
            m=heat.evaluate(sigma,pose);
            map.components.covariance=map.components.covariance+sigma^2*eye(2);
            scan.components.covariance=scan.components.covariance+sigma^2*eye(2);
            p=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            tc.verifyEqual(m.gradient,p.gradient,AbsTol=1e-12);
            tc.verifyEqual(m.gram,p.gram,AbsTol=1e-12);
            tc.verifyEqual(heat.evaluate(0,pose).score,native(pose).score,AbsTol=1e-12);
            tc.verifyEqual(heat.evaluate(sigma,truth).gradient,zeros(3,1),AbsTol=1e-12);
        end
        function axisFitIsTranslationInvariantAndRespectsYawBranch(tc)
            [map,scan,truth]=scene();
            pose=truth+[1;-1;pi+.1];
            [~,~,heat]=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            tc.verifyEqual(heat.axisSeed,[pose(1:2);truth(3)+pi],AbsTol=1e-12);
            tc.verifyEqual(heat.seed,truth+[0;0;2*pi],AbsTol=1e-12);
        end
        function singleClassRetainsUnresolvedYawAtCoarsestScale(tc)
            [map,scan,truth]=scene();
            map.components.semanticName(:)="pole";scan.components.semanticName(:)="pole";
            q=truth+[.4;-.4;.7];
            [~,~,heat]=localizationSupport.evaluateOverlapGradient(map,scan,q);
            tc.verifyEqual(heat.seed(3),q(3));
            tc.verifyTrue(all(isfinite(heat.seed)));
        end
        function endpointUsesOneNativeUpdate(tc)
            [map,scan,truth]=scene();
            start=truth+[3;-2;.45];
            [r,cfg]=runPair(map,scan,start);
            d=r.diagnostics.lidarOverlap;
            trace=d.annealing{2};
            [~,native]=localizationSupport.evaluateOverlapGradient(map,scan,start);
            tc.verifyTrue(trace.accepted);
            tc.verifyEqual(trace.widths([1,end]),[Inf,0]);
            tc.verifyEqual(native(r.pose(2,:).').score,trace.refinedEndpointScore,AbsTol=1e-10);
            tc.verifyGreaterThan(trace.refinedEndpointScore,trace.initialEndpointScore);
            m=native(trace.query);
            tc.verifyEqual(d.gradient(2,:).',m.gradient,AbsTol=1e-10);
            tc.verifyEqual(r.diagnostics.poseGram(:,:,2),m.gram,AbsTol=1e-10);
            % Independent physical joint equation with only the angular drift.
            theta=cfg.invariantObserver.theta;
            T=diag(theta.^[1,2,3,1,2,3,1,2]);C=eye(8);C=C([1 4 7],:);
            L=T*(cfg.invariantDesign.P\C.');
            A=zeros(8);A(7,8)=1;
            u=-m.gradient+m.gram*(trace.query-start);
            expected=(eye(8)+.1*(L*m.gram*C-A))\(.1*L*u);
            tc.verifyEqual(r.internalState(2,:).'-cfg.initialState,expected,AbsTol=1e-9);
        end
        function noArtificialCorrectionAtIdealAlignment(tc)
            [map,scan,truth]=scene();
            r=runPair(map,scan,truth);
            tc.verifyEqual(r.pose(2,:).',truth,AbsTol=1e-11);
            tc.verifyEmpty(r.diagnostics.lidarOverlap.annealing{1});
        end
        function preservedPredictionWinsAnExactTie(tc)
            [map,scan,~]=scene();
            point=scan.components;
            point.mean=zeros(4,2);
            point.covariance=repmat(eye(2),1,1,4);
            map.components=point;scan.components=point;
            r=runPair(map,scan,zeros(3,1));
            audit=r.diagnostics.lidarOverlap.annealing{2};
            tc.verifyFalse(audit.accepted);
            tc.verifyEqual(audit.widths,[Inf,0]);
            tc.verifyEqual(r.internalState,zeros(2,8));
        end
        function noSharedClassesWithdrawMapFeedback(tc)
            [map,scan,truth]=scene();
            scan.components.semanticName(:)="other";
            r=runPair(map,scan,truth);
            tc.verifyEmpty(r.diagnostics.lidarOverlap.annealing{2});
            tc.verifyFalse(any(r.diagnostics.lidarValid));
            tc.verifyEqual(r.diagnostics.lidarIncrement,zeros(2,8));
        end
    end
end

function [r,cfg]=runPair(map,scan,q)
    [~,cfg]=analyticalObserverDesign();
    cfg.initialState=zeros(8,1);cfg.initialState([1 4 7])=q;
    t=[0;.1];z=zeros(2,1);
    data.highRate=struct('time',t,'longitudinalSpeed',z,'longitudinalAcceleration',z, ...
        'lateralAcceleration',z,'bodyVelocityValid',false(2,1),'bodyAccelerationValid',false(2,1));
    lat=struct('time',t,'lateralVelocity',z);
    data.lidarOverlap=struct('map',map,'sources',{{scan;scan}});
    r=runFullLocalizationObserver(data,cfg,LateralInputs=lat);
end

function [map,scan,truth]=scene()
    c=struct('mean',[-4,-2;-3,-1;4,1;2,5],'covariance',repmat([.07,.01;.01,.04],1,1,4), ...
        'semanticName',["curb";"curb";"pole";"facade"],'mixtureWeight',[.4;.1;.2;.3], ...
        'numComponents',4,'repeatability',ones(4,1));
    scan=struct('components',c,'frameCalibration',lidarFrameCalibrationConfig());
    truth=[6;-3;.3];a=truth(3);R=[cos(a),-sin(a);sin(a),cos(a)];
    map=scan;
    map.components.mean=c.mean*R.'+truth(1:2).';
    map.components.covariance=pagemtimes(pagemtimes(R,c.covariance),R.');
end
