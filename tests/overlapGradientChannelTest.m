classdef (SharedTestFixtures={freshObserverGainsFixture}) overlapGradientChannelTest < matlab.unittest.TestCase
% overlapGradientChannelTest Scan-to-map same-class feature feedback.
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));setupVehicleLocalization;
        end
    end
    methods (Test)
        function curbAndPoleConstrainComplementaryDirections(tc)
            cloud=directionalScene();
            cfg=overlapGradientConfig();
            m=localizationSupport.evaluateOverlapGradient(cloud,cloud,zeros(3,1),cfg);

            curb=m.channels(1).coefficient*m.channels(1).gram;
            pole=m.channels(2).coefficient*m.channels(2).gram;
            tc.verifyGreaterThan(curb(2,2),9*pole(2,2));
            tc.verifyGreaterThan(pole(1,1),9*curb(1,1));
            tc.verifyEqual(m.gram,curb+pole,AbsTol=1e-12);

            % A tightly localized pole would dominate both axes by itself.
            cloud.components.mixtureWeight=[.6;.4];
            cloud.components.covariance=cat(3,diag([2,.02]),.002*eye(2));
            raw=localizationSupport.evaluateOverlapGradient(cloud,cloud,[.03;-.02;0]);
            pole=raw.channels(2);
            curb=raw.channels(1);
            tc.verifyGreaterThan(pole.coefficient*pole.gram(2,2),curb.coefficient*curb.gram(2,2));
            mobility=diag([.4,.25,.01]);
            m=observerInternal.profilePointOffsets(raw,mobility);
            tc.verifyEqual(m.score,raw.score);
            tc.verifyEqual(m.channels(1),curb);
            tc.verifyGreaterThan(curb.coefficient*curb.gram(2,2),.95*m.gram(2,2));
            tc.verifyGreaterThan(pole.coefficient*m.channels(2).gram(1,1),.99*m.gram(1,1));
            variance=mobility(2,2)*curb.coefficient*curb.supportFraction* ...
                (curb.gram(2,2)/curb.gram(1,1)-1);
            factor=1/(1+variance*pole.gram(2,2));
            tc.verifyEqual(m.channels(2).gradient(1:2),[1;factor].*pole.gradient(1:2),AbsTol=1e-12);
            tc.verifyEqual(m.channels(2).gram(2,:),factor*pole.gram(2,:),AbsTol=1e-12);
            tc.verifyGreaterThanOrEqual(min(eig(m.channels(2).gram)),-1e-12);
            tc.verifyEqual(observerInternal.profilePointOffsets(raw,zeros(3)),raw);
        end
        function directionalSharesRotateWithTheStreet(tc)
            scan=directionalScene();
            pose=[4,-3,1.1];
            map=scan;map.components=place(scan.components,pose);
            m=localizationSupport.evaluateOverlapGradient(map,scan,pose.');
            tangent=[cos(pose(3));sin(pose(3));0];
            normal=[-tangent(2);tangent(1);0];
            curb=m.channels(1).coefficient*m.channels(1).gram;
            along=(tangent.'*curb*tangent)/(tangent.'*m.gram*tangent);
            across=(normal.'*curb*normal)/(normal.'*m.gram*normal);
            tc.verifyGreaterThan(across,.95);
            tc.verifyLessThan(along,.02);
            U=[tangent normal [0;0;1]];
            mobility=diag([.6,.2,.1]);
            local=localizationSupport.evaluateOverlapGradient(scan,scan,zeros(3,1));
            local=observerInternal.profilePointOffsets(local,mobility);
            rotated=observerInternal.profilePointOffsets(m,U*mobility*U.');
            tc.verifyEqual(rotated.gram,U*local.gram*U.',AbsTol=1e-10);
        end
        function unsupportedClassCannotSupplyArtificialPrecision(tc)
            scan=directionalScene();map=scan;
            map.components.mean(1,:)=[0 20];
            pole=scan;pole.components=selectComponents(scan.components,2);
            pose=[.1;0;0];
            joint=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            alone=localizationSupport.evaluateOverlapGradient(pole,pole,pose);
            tc.verifyEqual(joint.gram,.15*alone.gram,AbsTol=1e-12);
            tc.verifyEqual(joint.gradient,.15*alone.gradient,AbsTol=1e-12);
            tc.verifyEqual(joint.channels(1).supportFraction,0);
            tc.verifyEqual(observerInternal.profilePointOffsets(joint,eye(3)),joint);
        end
        function singleClassPreservesCalibratedScoreAndGradient(tc)
            [map,scan]=centeredEllipse();
            pose=[.2;-.4;.12];
            cfg=overlapGradientConfig();
            m=localizationSupport.evaluateOverlapGradient(map,scan,pose,cfg);
            score=@(p)pairScore(map.components,scan.components,p,1/(pi*cfg.localMapRadius^2));
            tc.verifyEqual(m.score,score(pose),AbsTol=1e-13);
            d=[.2;-.3;.1];h=1e-6;
            tc.verifyEqual(m.gradient.'*d,(score(pose-h*d)-score(pose+h*d))/(2*h),AbsTol=1e-8);
            tc.verifyEqual(m.channels.coefficient,1);
            tc.verifyEqual(observerInternal.profilePointOffsets(m,eye(3)),m);
        end
        function directionalScoreDifferentiatesAtEveryScale(tc)
            [map,scan,truth]=scene();
            cfg=overlapGradientConfig();
            q=truth.'+[.14;-.15;.06];
            [m,native,heat]=localizationSupport.evaluateOverlapGradient(map,scan,q,cfg);
            [wide,blurred]=heat.evaluate(heat.widths(1),q);
            d=[.4;-.7;.2];h=1e-6;

            tc.verifyEqual((native(q+h*d).score-native(q-h*d).score)/(2*h),-m.gradient.'*d,AbsTol=1e-7);
            tc.verifyEqual((blurred(q+h*d).score-blurred(q-h*d).score)/(2*h),-wide.gradient.'*d,AbsTol=1e-7);
        end
        function pairPrecisionBoundsFiniteTranslationLoss(tc)
            [map,scan,truth]=scene();
            q=truth(:)+[.2;-.12;.07];
            [p,native]=localizationSupport.evaluateOverlapGradient(map,scan,q);
            delta=[.04 .08 0;-.5 .2 0;4 -6 0].';
            predicted=-p.gradient.'*delta-.5*sum(delta.*(p.gram*delta),1);
            actual=[native(q+delta(:,1)).score,native(q+delta(:,2)).score, ...
                native(q+delta(:,3)).score]-p.score;
            tc.verifyGreaterThanOrEqual(actual-predicted,-1e-12);
        end
        function alignedCurvatureMatchesTheScoreHessian(tc)
            [map,scan,truth]=scene();
            cfg=overlapGradientConfig();cfg.alignedGeometry=true;
            q=truth.';
            [m,native]=localizationSupport.evaluateOverlapGradient(map,scan,q,cfg);
            d=[.4;-.7;.2];h=1e-6;

            tc.verifyEqual(m.gradient,zeros(3,1),AbsTol=1e-10);
            tc.verifyGreaterThanOrEqual(min(eig(m.alignedCurvature-m.fieldGram)),-1e-10);
            tc.verifyGreaterThanOrEqual(min(eig(m.gram)),-1e-10);
            tc.verifyEqual((native(q+h*d).gradient-native(q-h*d).gradient)/(2*h),m.alignedCurvature*d,AbsTol=2e-7);
        end
        function isolatedPoleCannotOverruleDenseCurb(tc)
            scan=directionalScene();map=scan;
            map.components.mean(2,:)=[0,10];
            cfg=overlapGradientConfig();
            [local,evaluate]=localizationSupport.evaluateOverlapGradient(map,scan,zeros(3,1),cfg);
            falsePeak=evaluate([0;10;0]);

            tc.verifyGreaterThan(local.score,falsePeak.score);
            tc.verifyTrue(local.available);
            tc.verifyTrue(all(isfinite([local.gradient;local.gram(:)])));
            tc.verifyEqual(falsePeak.channels(1).gram,zeros(3));
            tc.verifyEqual(local.channels(2).coefficient,falsePeak.channels(2).coefficient);
            tc.verifyEqual(falsePeak.gradient,zeros(3,1));
            tc.verifyTrue(falsePeak.available);
            tc.verifyGreaterThan(falsePeak.gram(1,1),0);
        end
        function vanishingSupportProducesNoSingularDivision(tc)
            cloud=directionalScene();
            cloud.components.mixtureWeight=[.5;.5];
            cfg=overlapGradientConfig();
            [~,evaluate]=localizationSupport.evaluateOverlapGradient(cloud,cloud,zeros(3,1),cfg);
            weak=evaluate([0;5;0]);lost=evaluate([0;100;0]);

            tc.verifyGreaterThan(weak.score,0);
            tc.verifyLessThan(weak.score,1e-50);
            tc.verifyTrue(all(isfinite([weak.gradient;weak.gram(:)])));
            tc.verifyFalse(lost.available);
            tc.verifyEqual([lost.score;lost.gradient;lost.gram(:)],zeros(13,1));
        end
        function scanToMapScoreMatchesIndependentPairSum(testCase)
            [map,scan,truth]=scene();
            map.components=selectComponents(map.components,1:3);
            scan.components=selectComponents(scan.components,[1,3]);
            map.components.mixtureWeight=[.2;.3;.5];scan.components.mixtureWeight=[.8;.2];
            pose=truth(:)+[.15;-.1;.025];cfg=overlapGradientConfig();
            calc=@(z) pairScore(map.components,scan.components,z,1/(pi*cfg.localMapRadius^2));
            m=localizationSupport.evaluateOverlapGradient(map,scan,pose,cfg);
            [score,support]=pairScore(map.components,scan.components,pose,1/(pi*cfg.localMapRadius^2));
            testCase.verifyEqual(m.score,score,AbsTol=1e-12);
            testCase.verifyGreaterThanOrEqual(min(eig(m.gram)),-1e-12);
            testCase.verifyEqual(m.similarity,support,AbsTol=1e-12);
            for k=1:3
                e=zeros(3,1);e(k)=3e-6;
                testCase.verifyEqual(m.gradient(k),-(calc(pose+e)-calc(pose-e))/(2*e(k)),AbsTol=1e-7);
            end
        end
        function alignedGaussianPairUsesItsCombinedPrecision(testCase)
            [map,scan]=centeredEllipse();
            cfg=overlapGradientConfig();
            packet=localizationSupport.evaluateOverlapGradient(map,scan,zeros(3,1),cfg);
            covariance=map.components.covariance+scan.components.covariance;
            overlap=1/(2*pi*sqrt(det(covariance)));
            background=sqrt(overlap/(pi*cfg.localMapRadius^2));
            precision=(overlap/(overlap+background))*(covariance\eye(2));
            testCase.verifyEqual(packet.gram,blkdiag(precision,(9/16)*overlap/(overlap+background)),AbsTol=1e-12);
        end
        function featureChannelsMatchIndependentClassEvaluations(testCase)
            [map,source,truth]=scene();pose=truth(:)+[0.35;-0.2;0.04];
            cfg=overlapGradientConfig();
            result=localizationSupport.evaluateOverlapGradient(map,source,pose,cfg);
            names=unique(source.components.semanticName);
            testCase.verifyEqual([result.channels.name],names.');
            gradients=zeros(3,numel(names));metrics=zeros(3,3,numel(names));
            scores=zeros(size(names));mass=scores;
            for c=1:numel(names)
                indices=find(source.components.semanticName==names(c));
                fixed=map;moving=source;
                fixed.components=selectComponents(map.components,indices);
                moving.components=selectComponents(source.components,indices);
                one=localizationSupport.evaluateOverlapGradient(fixed,moving,pose,cfg);
                mass(c)=sum(moving.components.mixtureWeight);
                scores(c)=one.similarity;gradients(:,c)=one.gradient;metrics(:,:,c)=one.gram;
                testCase.verifyEqual(result.channels(c).supportFraction,scores(c),AbsTol=1e-12);
                testCase.verifyEqual(result.channels(c).gradient,one.gradient,AbsTol=1e-10);
                testCase.verifyEqual(result.channels(c).gram,one.gram,AbsTol=1e-10);
            end
            coeff=mass/sum(mass);
            testCase.verifyEqual(result.score,[result.channels.score]*coeff,AbsTol=1e-12);
            testCase.verifyEqual([result.channels.coefficient].',coeff,AbsTol=1e-12);
            testCase.verifyEqual(result.similarity,scores.'*coeff,AbsTol=1e-12);
            testCase.verifyEqual(result.gradient,gradients*coeff,AbsTol=1e-10);
            testCase.verifyEqual(result.gram,sum(metrics.*reshape(coeff,1,1,[]),3),AbsTol=1e-10);
        end
        function shapeOnlyYawEntersTheAscent(testCase)
            [map,scan]=centeredEllipse();angle=.32;pose=[0;0;angle];
            m=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            cfg=overlapGradientConfig();
            R=[cos(angle),-sin(angle);sin(angle),cos(angle)];
            scatter=diag([4,1])+R*diag([4,1])*R.';
            density=1/(2*pi*sqrt(det(scatter)));
            rho=sqrt((1/(8*pi))/(pi*cfg.localMapRadius^2));
            support=density/(density+rho);
            gamma=9/16;shapeYaw=gamma*sin(angle)*cos(angle)/(1+gamma*sin(angle)^2);
            testCase.verifyEqual(m.gradient,[0;0;support*shapeYaw],AbsTol=1e-14);
            J=[0 -1;1 0];rotated=R*diag([4,1])*R.';
            yawGram=.5*support*trace((scatter\(J*rotated-rotated*J))^2);
            testCase.verifyEqual(m.gram(:,3),[0;0;yawGram],AbsTol=1e-14);
        end
        function asymmetricMixtureHasZeroIdealGradientAndExactScoreGap(testCase)
            [map,scan]=centeredEllipse();
            c=scan.components;
            c.mean=[0,0;2,0];
            c.covariance=repmat(c.covariance,1,1,2);
            c.semanticName=repmat(c.semanticName,2,1);
            c.mixtureWeight=[0.8;0.2];c.repeatability=ones(2,1);c.numComponents=2;
            truth=[3,-2,.37];
            scan.components=c;map.components=place(c,truth);
            cfg=overlapGradientConfig();
            [aligned,frozen]=localizationSupport.evaluateOverlapGradient(map,scan,truth(:),cfg);
            testCase.verifyEqual(aligned.gradient,zeros(3,1),AbsTol=2e-13);
            w=c.mixtureWeight;
            self=pairOverlaps(c,c,eye(2),[0;0])*w;
            rho=sqrt((w.'*self)/(pi*cfg.localMapRadius^2));
            self=self/rho;
            Z=1+w.'*self;alpha=w.*(1+self)/Z;
            q=[.24;-.13;.08];pose=truth(:)+q;
            shifted=frozen(pose);
            R=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
            support=pairOverlaps(map.components,c,R,pose(1:2)).'*w/rho;
            t=(1+support)./(1+self);
            fieldGap=w.'*(self-support)/Z;
            divergence=alpha.'*(t-1-log(t));
            testCase.verifyGreaterThan(fieldGap,0);
            testCase.verifyGreaterThan(divergence,0);
            testCase.verifyEqual(aligned.score-shifted.score,fieldGap+divergence,AbsTol=2e-13);
            testCase.verifyEqual(frozen(truth(:)).gradient,aligned.gradient);
            % Change the map prior while keeping the scan calibration fixed.
            map.components.mixtureWeight=flip(w);
            measured=localizationSupport.evaluateOverlapGradient(map,scan,pose,cfg);
            support=pairOverlaps(map.components,c,R,pose(1:2)).'*flip(w)/rho;
            total=1+w.'*support;
            piMap=w.*(1+support)/total;
            expected=log(total)-alpha.'*log(alpha./piMap)+alpha.'*log(alpha./w);
            testCase.verifyEqual(measured.score,expected,AbsTol=2e-13);
            map.components.mixtureWeight=w;
            % The extra directional curvature is the weighted support-gradient square.
            step=1e-3;
            term=zeros(2,2);values=zeros(1,2);
            for side=1:2
                z=truth(:)+(2*side-3)*step*q;
                rot=[cos(z(3)),-sin(z(3));sin(z(3)),cos(z(3))];
                term(:,side)=pairOverlaps(map.components,c,rot,z(1:2)).'*w/rho;
                values(side)=frozen(z).score;
            end
            slope=diff(term,1,2)/(2*step);
            corrCurvature=w.'*(2*self-sum(term,2))/(Z*step^2);
            extra=sum(w.*slope.^2./(1+self))/Z;
            testCase.verifyGreaterThan(extra,0);
            testCase.verifyLessThanOrEqual(extra,max(self./(1+self))*corrCurvature+3e-8);
            testCase.verifyEqual((2*aligned.score-sum(values))/step^2,corrCurvature+extra,AbsTol=3e-8);
        end
        function halfTurnSymmetryPreservesTheIdealMaximum(testCase)
            [map,scan]=centeredEllipse();
            [aligned,frozen]=localizationSupport.evaluateOverlapGradient(map,scan,zeros(3,1));
            half=frozen([0;0;pi]);quarter=frozen([0;0;pi/2]);
            testCase.verifyEqual(half.score,aligned.score,AbsTol=1e-13);
            testCase.verifyEqual(half.gradient,zeros(3,1),AbsTol=1e-13);
            testCase.verifyLessThan(quarter.score,aligned.score);
        end
        function splittingAnIdenticalScanComponentPreservesFeedback(testCase)
            [map,scan,truth]=scene();pose=truth(:)+[.3;-.1;.06];
            before=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            scan.components=selectComponents(scan.components,[1,1,2:6]);
            scan.components.mixtureWeight(1:2)=[.06;.14];
            after=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            for field=["score","gradient","gram","similarity"]
                testCase.verifyEqual(after.(field),before.(field),AbsTol=5e-13);
            end
        end
        function withinClassWeightUnitsCancel(testCase)
            [map,source,truth]=scene();pose=(truth+[0.2,0.1,deg2rad(2)]).';
            a=localizationSupport.evaluateOverlapGradient(map,source,pose);
            map.components.mixtureWeight=0.25*map.components.mixtureWeight;
            source.components.mixtureWeight=0.3*source.components.mixtureWeight;
            b=localizationSupport.evaluateOverlapGradient(map,source,pose);
            testCase.verifyEqual(b.gradient,a.gradient,RelTol=1e-10,AbsTol=1e-12);
            testCase.verifyEqual(b.gram,a.gram,RelTol=1e-9,AbsTol=1e-9);
        end
        function eachObservationUsesItsOwnSupport(testCase)
            [map,scan]=centeredEllipse();
            c=selectComponents(scan.components,[1,1]);
            c.mean=[.25,0;15,0];c.mixtureWeight=[.4;.6];scan.components=c;
            pose=zeros(3,1);
            joint=localizationSupport.evaluateOverlapGradient(map,scan,pose);
            one=scan;one.components=selectComponents(c,1);
            near=localizationSupport.evaluateOverlapGradient(map,one,pose);
            one.components=selectComponents(c,2);
            far=localizationSupport.evaluateOverlapGradient(map,one,pose);
            testCase.verifyGreaterThan(near.similarity,.9);
            testCase.verifyLessThan(far.similarity,.01);
            cfg=overlapGradientConfig();
            self=pairOverlaps(c,c,eye(2),[0;0])*c.mixtureWeight;
            rho=sqrt((c.mixtureWeight.'*self)/(pi*cfg.localMapRadius^2));
            alpha=c.mixtureWeight.*(rho+self);
            alpha=alpha/sum(alpha);
            testCase.verifyGreaterThanOrEqual(min(eig(joint.gram)),-1e-12);
            density=pairOverlaps(map.components,c,eye(2),[0;0]);
            support=density./(rho+density);
            testCase.verifyEqual(joint.score,log1p(density/rho)*alpha,AbsTol=1e-12);
            testCase.verifyEqual(joint.similarity,support*alpha,AbsTol=1e-12);
            testCase.verifyEqual(joint.gradient(1),support*(alpha.*c.mean(:,1))/8,AbsTol=1e-12);
        end
        function missingOverlapIsUnavailableWithoutCorrection(testCase)
            [map,source,truth]=scene();
            far=localizationSupport.evaluateOverlapGradient(map,source,(truth+[500,0,0]).');
            testCase.verifyFalse(far.available);
            testCase.verifyEqual(far.gradient,zeros(3,1));testCase.verifyEqual(far.gram,zeros(3));
            empty=source;empty.components=selectComponents(source.components,[]);
            none=localizationSupport.evaluateOverlapGradient(map,empty,truth(:));
            testCase.verifyFalse(none.available);
        end
        function implicitUpdateMatchesNormalEquations(testCase)
            rng(20261008);J=randn(9,3);r=randn(9,1);pose=[1;2;0.1];
            design=fullObserverDesign();
            gradient=struct('gradient',J.'*r,'gram',J.'*J,'linearizationPose',pose);
            G=zeros(3,7);G(1,1)=1;G(2,4)=1;G(3,7)=1;
            [b,auditB]=localizationSupport.computeLidarMatchedCorrection(gradient,pose,G,design,StepSize=.1);
            M=J*G;
            expected=-(design.P+.1*(M.'*M))\(.1*M.'*r);
            testCase.verifyEqual(b,expected,AbsTol=1e-12);
            testCase.verifyEqual(auditB.gram.matrix,J.'*J,AbsTol=1e-12);
            testCase.verifyEqual(auditB.representation,"predictedPoseGradient");
            testCase.verifyTrue(auditB.jumpNonexpansive);
        end
        function gradientRequiresTheGram(testCase)
            design=fullObserverDesign();G=zeros(3,7);G(1,1)=1;G(2,4)=1;G(3,7)=1;
            pose=zeros(3,1);m=struct('gradient',[1;2;3],'linearizationPose',pose);
            testCase.verifyError(@()localizationSupport.computeLidarMatchedCorrection(m,pose,G,design), ...
                'VehicleLocalization:MissingLidarGram');
            m.gram=diag([5,0,40]);step=.1;
            numerical=localizationSupport.computeLidarMatchedCorrection(m,pose,G,design, ...
                StepSize=step);
            testCase.verifyEqual(numerical,-step*((design.P+step*G.'*m.gram*G)\(G.'*m.gradient)),AbsTol=2e-14);
        end
        function gradientRejectsStaleOrAmbiguousInput(testCase)
            design=fullObserverDesign();G=zeros(3,7);G(1,1)=1;G(2,4)=1;G(3,7)=1;
            stale=struct('gradient',[1;0;0],'gram',eye(3),'linearizationPose',[0;0;0]);
            testCase.verifyError(@()localizationSupport.computeLidarMatchedCorrection(stale,[1;0;0],G,design), ...
                'VehicleLocalization:StaleLidarLinearization');
            ambiguous=stale;ambiguous.pose=[0;0;0];
            testCase.verifyError(@()localizationSupport.computeLidarMatchedCorrection(ambiguous,[0;0;0],G,design), ...
                'VehicleLocalization:AmbiguousLidarMeasurement');
            registration=rmfield(stale,'gram');registration.pairPrecision=eye(3);
            testCase.verifyError(@()localizationSupport.computeLidarMatchedCorrection(registration,zeros(3,1),G,design), ...
                'VehicleLocalization:AmbiguousLidarMeasurement');
            both=stale;both.residual=0;both.jacobian=zeros(1,3);both.weights=1;
            testCase.verifyError(@()localizationSupport.computeLidarMatchedCorrection(both,[0;0;0],G,design), ...
                'VehicleLocalization:AmbiguousLidarMeasurement');
        end
        function channelOverlapReducesErrorOnTheTwoMetrePerSecondRoute(testCase)
            f=movingFixture(20);r=runFullLocalizationObserver(f.data,f.cfg,LateralInputs=f.lateral);
            error=r.pose-f.truth;error(:,3)=atan2(sin(error(:,3)),cos(error(:,3)));
            testCase.verifyEqual(r.diagnostics.lidarChannel,"overlapGradient");
            testCase.verifyTrue(all(r.diagnostics.lidarOverlap.available(2:end)));
            audit=r.diagnostics.lidarOverlap;
            testCase.verifyEqual([audit.channels{end}.name],["curb","pole","trafficSign"]);
            testCase.verifyGreaterThan(norm(error(1,1:2)),0.2);
            testCase.verifyTrue(all(isfinite(r.internalState),'all'));
            testCase.verifyLessThan(norm(error(end,1:2)),.1*norm(error(1,1:2)));
            testCase.verifyLessThan(abs(error(end,3)),.1*abs(error(1,3)));
            testCase.verifyTrue(all(r.diagnostics.observedSpeedWithinIssDomain));
            testCase.verifyFalse(r.diagnostics.allTheoremHypothesesVerified);
            testCase.verifyEqual(r.diagnostics.lidarMatched{end}.representation,"predictedPoseGradient");
        end
        function unavailableFramesWithdrawOnlyTheLidarCorrection(testCase)
            f=movingFixture(2);f.data.lidarOverlap.valid=true(numel(f.data.highRate.time),1);
            f.data.lidarOverlap.valid(8:12)=false;
            r=runFullLocalizationObserver(f.data,f.cfg,LateralInputs=f.lateral);
            testCase.verifyEqual(r.diagnostics.gnssPoseValid(8:12) | r.diagnostics.lidarValid(8:12),false(5,1));
            testCase.verifyFalse(any(r.diagnostics.lidarOverlap.evaluated(8:12)));
            testCase.verifyEqual(r.diagnostics.positionCorrection(8:12,3:4),zeros(5,2));
        end
        function evidenceWeightsScaleMassesBeforeBalancing(testCase)
            [map,source,truth]=scene();pose=(truth+[0.2,-0.1,deg2rad(1)]).';
            % Uniform scaling preserves every mass fraction in the scan.
            plain=localizationSupport.evaluateOverlapGradient(map,source,pose);
            source.components.temporalStability=ones(6,1);source.components.temporalStability(4)=0.5;
            weighted=localizationSupport.evaluateOverlapGradient(map,source,pose);
            testCase.verifyGreaterThan(norm(weighted.gradient-plain.gradient),1e-6*norm(plain.gradient));
            uniform=source;uniform.components.temporalStability=0.5*ones(6,1);
            same=localizationSupport.evaluateOverlapGradient(map,uniform,pose);
            testCase.verifyEqual(same.gradient,plain.gradient,RelTol=1e-9,AbsTol=1e-12);
            zeroed=source;zeroed.components.temporalStability(4:5)=0;
            noPoles=localizationSupport.evaluateOverlapGradient(map,zeroed,pose);
            testCase.verifyFalse(ismember("pole",noPoles.sharedClasses));
        end
        function rejectsStaleOverlapOptions(testCase)
            [map,source,pose]=scene();settings=overlapGradientConfig();
            settings.unrecognizedOption=true;
            testCase.verifyError(@()localizationSupport.evaluateOverlapGradient(map,source,pose(:),settings), ...
                'VehicleLocalization:StaleLidarScore');
        end
        function overlapChannelIsExclusive(testCase)
            f=movingFixture(1);
            ambiguous=f.data;n=numel(f.lateral.time);
            ambiguous.lidar=struct('time',f.lateral.time,'pose',zeros(n,3), ...
                'information',repmat(eye(3),1,1,n),'valid',true(n,1),'delay',0);
            testCase.verifyError(@()runFullLocalizationObserver(ambiguous,f.cfg,LateralInputs=f.lateral), ...
                'VehicleLocalization:AmbiguousLidarInput');
        end
    end
end

function cloud=directionalScene()
    [~,cloud]=centeredEllipse();
    c=selectComponents(cloud.components,[1;1]);
    c.semanticName=["curb";"pole"];
    c.mixtureWeight=[.85;.15];
    c.covariance=cat(3,diag([16,.01]),.04*eye(2));
    cloud.components=c;
end

function [map,scan]=centeredEllipse()
    [~,scan]=scene();c=selectComponents(scan.components,1);
    c.mean=[0,0];c.mixtureWeight=1;c.covariance=diag([4,1]);scan.components=c;map=scan;
end

function [score,support]=pairScore(map,scan,pose,background)
    rotation=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
    pairs=pairOverlaps(map,scan,rotation,pose(1:2));
    a=map.mixtureWeight/sum(map.mixtureWeight);
    beta=scan.mixtureWeight/sum(scan.mixtureWeight);
    self=pairOverlaps(scan,scan,eye(2),[0;0])*beta;
    rho=sqrt(background*(beta.'*self));
    beta=beta.*(rho+self);beta=beta/sum(beta);
    density=a.'*pairs;
    score=log1p(density/rho)*beta;
    if nargout<2,return;end
    support=(density./(rho+density))*beta;
end

function pairs=pairOverlaps(map,scan,rotation,translation)
    pairs=zeros(map.numComponents,scan.numComponents);
    for i=1:map.numComponents
        for j=1:scan.numComponents
            scatter=map.covariance(:,:,i)+rotation*scan.covariance(:,:,j)*rotation.';
            delta=map.mean(i,:).'-translation-rotation*scan.mean(j,:).';
            pairs(i,j)=exp(-0.5*delta.'*(scatter\delta))/(2*pi*sqrt(det(scatter)));
        end
    end
end

function [map,source,truth]=scene()
% Two curbs, two poles and one sign, expressed in world and body coordinates.
    means=[-6 -3;0 -3.2;6 -3;-2 4;3 4.5;7 2];
    covariance=cat(3,[2.5 0;0 0.03],[2.5 0;0 0.03],[2.5 0;0 0.03], ...
        [0.04 0;0 0.04],[0.05 0.01;0.01 0.04],[0.2 0.05;0.05 0.03]);
    c=struct('mean',means,'covariance',covariance, ...
        'semanticName',["curb";"curb";"curb";"pole";"pole";"trafficSign"], ...
        'mixtureWeight',[0.2;0.2;0.2;0.15;0.15;0.1],'numComponents',6);
    c.repeatability=ones(6,1);
    truth=[100,50,deg2rad(20)];
    source=struct('components',c,'frameCalibration',lidarFrameCalibrationConfig());
    map=source;map.components=place(c,truth);
end

function c=place(c,pose)
    r=[cos(pose(3)) -sin(pose(3));sin(pose(3)) cos(pose(3))];
    c.mean=c.mean*r.'+pose(1:2);
    for k=1:c.numComponents,c.covariance(:,:,k)=r*c.covariance(:,:,k)*r.';end
end

function c=selectComponents(c,keep)
    c.mean=c.mean(keep,:);c.covariance=c.covariance(:,:,keep);c.semanticName=c.semanticName(keep);
    c.mixtureWeight=c.mixtureWeight(keep);c.repeatability=c.repeatability(keep);c.numComponents=numel(keep);
end

function f=movingFixture(duration,offset)
% Constant-speed straight drive; every source is the map in current body axes.
% OFFSET is the initial [x y psi] estimate error in world axes.
    arguments
        duration (1,1) double
        offset (1,3) double=[0.25,-0.20,deg2rad(1)]
    end
    [map,source,start]=scene();
    t=(0:.1:duration).';n=numel(t);zero=zeros(n,1);speed=2;
    truth=[start(1)+speed*cos(start(3))*t,start(2)+speed*sin(start(3))*t,start(3)+zero];
    sources=cell(n,1);
    for k=1:n
        inverse=[-truth(k,1:2)*[cos(truth(k,3)) -sin(truth(k,3));sin(truth(k,3)) cos(truth(k,3))],-truth(k,3)];
        sources{k}=source;sources{k}.components=place(map.components,inverse);
    end
    high=struct('time',t,'longitudinalSpeed',speed+zero,'longitudinalAcceleration',zero, ...
        'lateralAcceleration',zero,'yawRate',zero);
    lateral=struct('time',t,'lateralVelocity',zero,'yawRate',zero,'sideSlipAngleRate',zero);
    data=struct('highRate',high,'lidarOverlap',struct('map',map,'sources',{sources}));
    cfg=freshObserverTestConfig();
    initial=truth(1,:)+offset;
    cfg.initialState=[initial(1);speed*cos(start(3));0;initial(2);speed*sin(start(3));0;initial(3)];
    f=struct('data',data,'lateral',lateral,'cfg',cfg,'truth',truth);
end

function design=fullObserverDesign()
    design=struct('P',eye(7)/4,'T',eye(7),'theta',1);
end
