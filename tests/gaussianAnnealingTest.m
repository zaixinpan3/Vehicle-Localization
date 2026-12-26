classdef (SharedTestFixtures={freshObserverGainsFixture}) gaussianAnnealingTest < matlab.unittest.TestCase
    properties (TestParameter)
        poseChannel=struct('positionOnly',[true false],'headingOnly',[false true])
    end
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
            tc.verifyEqual(4*sigma^2*(1+2*sigma/settings.localMapRadius)*gap,1,AbsTol=.002);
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
            tc.verifyEqual(heat.axisPoses(:,2),truth+[0;0;2*pi],AbsTol=1e-12);
            tc.verifyEqual(heat.seed,truth+[0;0;2*pi],AbsTol=1e-12);
        end
        function translationVotesSurviveAPartialMapView(tc)
            [map,scan,truth]=scene();
            c=map.components;
            c.mean=[c.mean;c.mean(1,:)+[25 -10]];
            c.semanticName=[c.semanticName;c.semanticName(1)];
            c.covariance=cat(3,c.covariance,c.covariance(:,:,1));
            c.mixtureWeight=[c.mixtureWeight;.1];
            c.repeatability=ones(5,1);c.numComponents=5;map.components=c;
            [~,~,a]=localizationSupport.evaluateOverlapGradient(map,scan,truth+[2;1;.1]);
            [~,~,b]=localizationSupport.evaluateOverlapGradient(map,scan,truth+[-1;2;-.2]);
            tc.verifyGreaterThan(norm(a.seed(1:2)-truth(1:2)),1);
            tc.verifyEqual(a.axisPoses(:,1),truth,AbsTol=1e-12);
            tc.verifyEqual(b.axisPoses,a.axisPoses,AbsTol=1e-12);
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
            tc.verifyEqual(trace.motionWork,0);
            tc.verifyEqual(trace.widths([1,end]),[Inf,0]);
            tc.verifyEqual(native(r.pose(2,:).').score,trace.refinedEndpointScore,AbsTol=1e-10);
            tc.verifyGreaterThan(trace.refinedEndpointScore,trace.initialEndpointScore);
            m=native(trace.query);
            % Solve the physical equations with the offsets still present.
            theta=cfg.invariantObserver.theta;
            T=diag(theta.^[1,2,3,1,2,3,1,2]);C=eye(8);C=C([1 4 7],:);
            L=T*(cfg.invariantDesign.P\C.');
            A=zeros(8);A(7,8)=1;
            M=.1*C*((eye(8)-.1*A)\L);
            U=zeros(3,2);
            for j=1:2
                c=m.channels(j);
                [V,e]=eig(c.gram(1:2,1:2),'vector');
                [strong,k]=max(e);n=V(:,k);
                U(1:2,j)=n*sqrt(c.coefficient*c.supportFraction* ...
                    (strong/min(e)-1)*(n.'*M(1:2,1:2)*n));
            end
            pole=m.channels(3);
            F=pole.gram;shift=trace.query-start;
            system=[eye(8)+.1*(L*m.gram*C-A),.1*pole.coefficient*L*F*U; ...
                U.'*F*C,eye(2)+U.'*F*U];
            rhs=[.1*L*(m.gram*shift-m.gradient);U.'*(F*shift-pole.gradient)];
            expected=system\rhs;
            tc.verifyEqual(r.internalState(2,:).'-cfg.initialState,expected(1:8),AbsTol=1e-9);
            effective=observerInternal.profilePointOffsets(m,M);
            tc.verifyEqual(d.gradient(2,:).',effective.gradient,AbsTol=1e-10);
            tc.verifyEqual(r.diagnostics.poseGram(:,:,2),effective.gram,AbsTol=1e-10);
        end
        function strongerEndpointCanMoveAwayFromAPoseObservation(tc,poseChannel)
            [map,scan,peak]=scene();
            target=peak+[3;-2;.45];
            free=runPair(map,scan,target);
            r=runPair(map,scan,target,target,repmat(poseChannel,2,1));
            w=r.diagnostics.lidarOverlap.annealing{2};
            tc.verifyTrue(free.diagnostics.lidarOverlap.annealing{2}.accepted);
            tc.verifyLessThan(norm(free.pose(2,1:2).'-peak(1:2)),.1);
            tc.verifyLessThan(abs(free.pose(2,3)-peak(3)),deg2rad(.5));
            tc.verifyEqual([r.diagnostics.gnssPositionValid(2),r.diagnostics.independentHeadingValid(2)],poseChannel);
            tc.verifyTrue(w.accepted);
            tc.verifyGreaterThan(w.refinedEndpointScore-w.motionWork,w.initialEndpointScore);
            observed=poseChannel([1 1 2]);
            before=w.initialEndpoint-target;
            after=r.pose(2,:).'-target;
            tc.verifyGreaterThan(norm(after(observed)),norm(before(observed)));
        end
        function strongerMatchCanImproveBothPoseResiduals(tc)
            [map,scan,truth]=scene();
            r=runPair(map,scan,truth+[3;-2;.45],truth,true(2,2));
            w=r.diagnostics.lidarOverlap.annealing{2};
            before=w.initialEndpoint-truth;
            after=r.pose(2,:).'-truth;
            tc.verifyTrue(w.accepted);
            tc.verifyGreaterThan(w.refinedEndpointScore,w.initialEndpointScore);
            tc.verifyLessThan(norm(after(1:2)),norm(before(1:2)));
            tc.verifyLessThan(abs(after(3)),abs(before(3)));
        end
        function endpointScoreUsesOnboardMobility(tc)
            [map,scan,truth]=scene();
            q=truth+[.5;0;1.1];
            [p,native,heat]=localizationSupport.evaluateOverlapGradient(map,scan,q);
            choose=@(M)observerInternal.annealQuery(p,native,heat,zeros(3,1), ...
                M,eye(3),true(1,3),zeros(0,3));
            M=diag([1 1 .5]);
            [m,~,chosen]=choose(M);
            [~,~,faster]=choose(diag([1 1 8]));
            tc.verifyTrue(chosen.accepted);
            tc.verifyTrue(faster.accepted);
            pose=q+M*((eye(3)+m.gram*M)\(m.gram*(m.linearizationPose-q)-m.gradient));
            tc.verifyEqual(chosen.refinedEndpointScore,native(pose).score,AbsTol=1e-12);
            tc.verifyGreaterThan(faster.refinedEndpointScore,faster.initialEndpointScore);
            tc.verifyEqual([chosen.motionWork,faster.motionWork],[0 0]);
        end
        function endpointRankingFollowsPoseAvailability(tc)
            [map,scan,peak]=scene();
            target=peak+[3;-2;.45];
            valid=[true;true;false;true];
            r=runPair(map,scan,target,target,[valid valid]);
            w=r.diagnostics.lidarOverlap.annealing;
            tc.verifyEqual(r.diagnostics.gnssPositionValid,valid);
            tc.verifyEqual(r.diagnostics.independentHeadingValid,valid);
            tc.verifyTrue(w{2}.accepted);
            endpoints=[w{2:4}];
            tc.verifyGreaterThanOrEqual([endpoints.refinedEndpointScore]-[endpoints.motionWork], ...
                [endpoints.initialEndpointScore]);
            [~,native]=localizationSupport.evaluateOverlapGradient(map,scan,target);
            tc.verifyEqual(w{4}.refinedEndpointScore,native(r.pose(4,:).').score,AbsTol=1e-10);
        end
        function noArtificialCorrectionAtIdealAlignment(tc)
            [map,scan,truth]=scene();
            r=runPair(map,scan,truth);
            tc.verifyEqual(r.pose(2,:).',truth,AbsTol=1e-11);
            tc.verifyEmpty(r.diagnostics.lidarOverlap.annealing{1});
        end
        function endpointChargesOnlyMeasuredMotionDirections(tc)
            % The peaks at 0 m and 6 m flank the weak local peak at 3 m.
            point=struct('mean',[0 0],'covariance',.01*eye(2),'semanticName',"pole", ...
                'mixtureWeight',1,'numComponents',1,'repeatability',1);
            scan=struct('components',point,'frameCalibration',lidarFrameCalibrationConfig());
            q=[3;0;0];
            map.frameCalibration=scan.frameCalibration;
            map.components=struct('mean',[0 0;3 0;6 0],'covariance',repmat(.01*eye(2),1,1,3), ...
                'semanticName',repmat("pole",3,1),'mixtureWeight',[.399;.001;.6], ...
                'numComponents',3,'repeatability',ones(3,1));
            [p,native,heat]=localizationSupport.evaluateOverlapGradient(map,scan,q);
            % Supply both peaks directly to isolate endpoint selection.
            heat.seed=zeros(3,1);
            heat.axisPoses=[6;0;0];
            tc.verifyGreaterThan(native(heat.axisPoses).score,native(heat.seed).score);
            M=[.4 .03 0;.03 .2 0;0 0 .13];
            joint=@(D,poseRows)observerInternal.annealQuery(p,native,heat,zeros(3,1), ...
                M,eye(3),poseRows,D);
            [~,~,held]=joint(eye(3),[true true false]);
            D=[.4 sqrt(.84) 0];
            [~,~,blind]=joint(D,false(1,3));
            [~,~,headingOnly]=joint(D,[false false true]);
            [selected,~,free]=joint(D,[true true false]);
            endpoint=q+M*((eye(3)+selected.gram*M)\ ...
                (selected.gram*(selected.linearizationPose-q)-selected.gradient));
            d=D*(endpoint-free.initialEndpoint);
            tc.verifyFalse(held.accepted);
            tc.verifyFalse(blind.accepted);
            tc.verifyFalse(headingOnly.accepted);
            tc.verifyTrue(free.accepted);
            tc.verifyEqual(free.seedIndex,3);
            tc.verifyGreaterThan(free.motionWork,0);
            tc.verifyEqual(free.motionWork,.5*d^2/(D*M*D.'),AbsTol=1e-10);
            tc.verifyGreaterThan(free.refinedEndpointScore-free.motionWork,free.initialEndpointScore);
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

function [r,cfg]=runPair(map,scan,q,target,valid)
    cfg=freshObserverTestConfig();
    cfg.initialState=zeros(8,1);cfg.initialState([1 4 7])=q;
    if nargin<5,valid=false(2,2);end
    n=size(valid,1);t=(0:n-1)'*.1;z=zeros(n,1);
    data.highRate=struct('time',t,'longitudinalSpeed',z,'longitudinalAcceleration',z, ...
        'lateralAcceleration',z,'bodyVelocityValid',false(n,1),'bodyAccelerationValid',false(n,1));
    lat=struct('time',t,'lateralVelocity',z);
    data.lidarOverlap=struct('map',map,'sources',{repmat({scan},n,1)});
    if nargin==5
        R=[cos(target(3)),-sin(target(3));sin(target(3)),cos(target(3))];
        antenna=target(1:2)+R*cfg.gnss.outputPoint.bodyOffset(:);
        data.gnss=struct('time',t,'position',repmat(antenna.',n,1),'valid',valid(:,1),'delay',0);
        data.gnssHeading=struct('time',t,'heading',repmat(target(3),n,1),'valid',valid(:,2),'delay',0);
    end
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
