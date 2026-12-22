classdef localizationSourceWindowTest < matlab.unittest.TestCase
% localizationSourceWindowTest Causal odometry transport and information scope.
    properties (TestParameter)
        nonmonotonicTime={0,-.1}
    end
    methods (TestClassSetup)
        function paths(testCase)
            root=fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
            setupVehicleLocalization();
        end
    end
    methods (Test)
        function detectorPassesCalibratedReturnsToTheWindow(t)
            [x,y]=meshgrid(3:.16:13,-5:.16:5);
            ground=[x(:),y(:),-1.7*ones(numel(x),1)];
            angle=(0:95)'*pi/6;
            shaft=[8.05+.04*cos(angle),.05+.04*sin(angle),linspace(-1.6,3,numel(angle)).'];
            [y,z]=meshgrid(-5:.1:5,-1.7:.12:4);
            xyz=[ground;shaft;12*ones(numel(y),1),y(:),z(:)];
            frame=struct('x',xyz(:,1),'y',xyz(:,2),'z',xyz(:,3));
            cfg=perceptionConfig("KITTI");
            cfg.frameCalibration.translation=[1 .2 2];
            R=[1 0 0;0 cos(.1) -sin(.1);0 sin(.1) cos(.1)];
            cfg.coarseProbabilityCloud.projectionRotation=R;
            scan=perceiveSemanticReturns(frame,cfg);
            reference=perceiveCoarseProbabilityCloud(frame,cfg);
            counts=[nnz(scan.semanticId==1);nnz(scan.semanticId==2)];
            t.verifyGreaterThan(counts,0);
            t.verifyEqual(counts,reference.sourceSummary.selectedHitCount);
            expected=(xyz+cfg.frameCalibration.translation)*R.';
            t.verifyTrue(all(ismembertol(scan.xyz,expected,1e-7,'ByRows',true)));
            t.verifyFalse(isfield(scan,'components'));
        end

        function emptyWindowEmitsNoFeatures(t)
            scan=semanticScan(zeros(0,3));
            [~,h]=localizationSupport.updateLocalizationSourceWindow(scan,0,[0 0 0],[]);
            [cloud,~,details,now]=localizationSupport.updateLocalizationSourceWindow(scan,.1,[0 0 0],h);
            t.verifyEmpty(cloud.components.mean);
            t.verifyEmpty(now.heightEvidence.available);
            t.verifyEqual(details.retainedReturnCount,0);
        end

        function noMotionClearsHistoryAndUsesOnlyFreshReturns(t)
            scan=semanticScan([3 1 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(scan,0,[0 0 0],[]);
            now=semanticScan([7 2 1]);
            [cloud,h,d,current]=localizationSupport.updateLocalizationSourceWindow( ...
                now,.1,nan(1,3),h,localizationSourceWindowConfig(),0);
            t.verifyEmpty(h.time);
            t.verifyEmpty(h.scans);
            t.verifyFalse(d.historyTransportApplied);
            t.verifyEqual(cloud.components.mean,[7 2]);
            t.verifyEqual(current.heightEvidence.mean,now.xyz);
            t.verifyFalse(isfield(cloud.components,'temporalStability'));
            t.verifyEqual(current.observationScope,"currentAcquisitionWithoutMotion");
            [after,~]=localizationSupport.updateLocalizationSourceWindow(now,.2,[0 0 0],h);
            t.verifyEmpty(after.components.mean);
        end

        function newMotionSegmentRestartsConfirmation(t)
            a=semanticScan([2 0 1]);cfg=localizationSourceWindowConfig();
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg,1);
            [first,h,d]=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h,cfg,2);
            [second,~]=localizationSupport.updateLocalizationSourceWindow(a,.2,[0 0 0],h,cfg,2);
            t.verifyEmpty(first.components.mean);
            t.verifyFalse(d.historyTransportApplied);
            t.verifyEqual(second.components.detectionFrameCount,2);
        end

        function alignsPointsBeforeBinningAndNeverRewarpsHistory(t)
            a=semanticScan([3 1 2;3.2 1 1;2.8 1 0]);
            b=semanticScan([1 -2 0;1 -2.2 1;1 -1.8 2]);
            cfg=localizationSourceWindowConfig();
            cfg.translationStdMPerSqrtSecond=0; cfg.yawStdRadPerSqrtSecond=0;
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg);
            [cloud,h,d]=localizationSupport.updateLocalizationSourceWindow(b,.1,[1 0 pi/2],h,cfg);
            t.verifyEqual(h.scans{1}.xyz,a.xyz);
            t.verifyTrue(d.historyTransportApplied);
            t.verifyEqual(d.retainedReturnCount,6);
            t.verifyEqual(cloud.components.mean,[1 -2],AbsTol=1e-13);
            t.verifyEqual(cloud.components.covariance,diag([.01,.08/3+.0001]),AbsTol=1e-13);
        end

        function independentOfOdometryOrigin(t)
            a=semanticScan([3 1 2]);b=semanticScan([1 -2 1]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            expected=localizationSupport.updateLocalizationSourceWindow(b,.1,[1 0 pi/2],h);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[7e5 43e5 .7],[]);
            actual=localizationSupport.updateLocalizationSourceWindow(b,.1, ...
                [7e5+cos(.7) 43e5+sin(.7) .7+pi/2],h);
            t.verifyEqual(actual.components.mean,expected.components.mean,AbsTol=1e-9);
            t.verifyEqual(actual.components.covariance,expected.components.covariance,AbsTol=1e-10);
        end

        function repeatedFeatureOutlastsAMissButExpires(t)
            a=semanticScan([2 1 0]);blank=semanticScan(zeros(0,3));
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            [seen,h]=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h);
            [held,h,~,current]=localizationSupport.updateLocalizationSourceWindow(blank,.2,[.1 0 0],h);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(blank,.25,[.1 0 0],h);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(blank,.3,[.1 0 0],h);
            [gone,h,d]=localizationSupport.updateLocalizationSourceWindow(blank,.35,[.1 0 0],h);
            t.verifyEqual(held.components.mean,[1.9 1],AbsTol=1e-13);
            t.verifyLessThan(held.components.temporalStability,seen.components.temporalStability);
            t.verifyEmpty(current.components.mean);
            t.verifyEmpty(gone.components.mean);
            t.verifyNumElements(h.scans,5);
            t.verifyEqual(d.oldestTimestamp,.1);
        end

        function oldEvidenceExpiresAcrossAcquisitionGap(t)
            a=semanticScan([2 1 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            [cloud,h,d]=localizationSupport.updateLocalizationSourceWindow(a,.5,[0 0 0],h);
            t.verifyEqual(h.time,.5);
            t.verifyEmpty(cloud.components.mean);
            t.verifyEqual(d.frameCount,1);
        end

        function rejectsRepeatedOrReversedTime(t,nonmonotonicTime)
            a=semanticScan([2 1 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(a,nonmonotonicTime,[0 0 0],h), ...
                'VehicleLocalization:NonmonotonicWindowTime');
        end

        function historyRequiresSameCalibrationAndClassDictionary(t)
            a=semanticScan([2 1 0]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            b=a;b.grid.frameCalibration.translation(1)=.1;
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(b,.1,[0 0 0],h), ...
                'VehicleLocalization:CalibrationMismatch');
            b=a;b.grid.semanticNames=flip(b.grid.semanticNames);
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(b,.1,[0 0 0],h), ...
                'VehicleLocalization:WindowClassMismatch');
        end

        function rejectsOneFrameHorizon(t)
            a=semanticScan([1 2 3]);cfg=localizationSourceWindowConfig();cfg.maximumFrames=1;
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[],cfg), ...
                'VehicleLocalization:InvalidWindowConfiguration');
        end

        function flashCannotConfirmItselfOrChangeAnotherClass(t)
            a=semanticScan([1 0 0]);
            flash=semanticScan([1 0 0;repmat([1 0 2],250,1);5 5 0],[2;ones(250,1);2]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            [cloud,~,d]=localizationSupport.updateLocalizationSourceWindow(flash,.1,[0 0 0],h);
            t.verifyEqual(d.retainedReturnCount,2);
            t.verifyEqual(cloud.components.semanticName,"pole");
            t.verifyEqual(cloud.components.mean,[1 0]);
            t.verifyEqual(cloud.components.detectionFrameCount,2);
        end

        function duplicatingAnAcquisitionDoesNotMultiplyItsVote(t)
            a=semanticScan([1 0 0]);dense=semanticScan(repmat([1 0 0],500,1));
            [first,h]=localizationSupport.updateLocalizationSourceWindow(dense,0,[0 0 0],[]);
            actual=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            expected=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h);
            t.verifyEmpty(first.components.mean);
            t.verifyEqual(actual.components.detectionFrameCount,2);
            t.verifyEqual(actual.components.temporalStability,expected.components.temporalStability,AbsTol=1e-13);
        end

        function pooledResultsCannotReenterHistory(t)
            a=semanticScan([1 2 3]);
            [~,h]=localizationSupport.updateLocalizationSourceWindow(a,0,[0 0 0],[]);
            [cloud,h]=localizationSupport.updateLocalizationSourceWindow(a,.1,[0 0 0],h);
            t.verifyError(@()localizationSupport.updateLocalizationSourceWindow(cloud,.2,[0 0 0],h), ...
                'VehicleLocalization:AlreadyStackedSource');
        end
    end
end
